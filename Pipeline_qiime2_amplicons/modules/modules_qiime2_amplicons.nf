#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Processes for workflow_qiime2_amplicons.nf


// -----------------------------------------------------------------------------
/*
 * Validate input FASTQ files.
 * Input   : sample ID and single-end or paired-end FASTQ files
 * Output  : validation status for each sample
 * Purpose : identify samples containing empty FASTQ files before downstream analysis
 */
process CHECK_FASTQ {
    label 'maxforks_high', 'mem_mid', 'python'

    input:
        tuple val(sample_id),
              path(r1),
              path(r2)

    output:
        tuple val(sample_id),
              path(r1),
              path(r2),
              path("status.txt")

    script:
    def check_r2 = params.paired_end ? """
    if ! zcat -f "${r2}" | awk 'NR % 4 == 2 && length(\$0) > 0 { found=1; exit } END { exit(found ? 0 : 1) }'; then
        status="EMPTY"
        echo "${r2}" >> empty_fastq.log
    fi
    """ : ""

    """
    status="OK"

    if ! zcat -f "${r1}" | awk 'NR % 4 == 2 && length(\$0) > 0 { found=1; exit } END { exit(found ? 0 : 1) }'; then
        status="EMPTY"
        echo "${r1}" > empty_fastq.log
    fi

    ${check_r2}

    echo "\${status}" > status.txt
    """
}


// -----------------------------------------------------------------------------
/*
* Custom 23S–5S reference database
* Input   : FASTA sequences and associated taxonomy file
* Output  : trained Naive Bayes classifier (QIIME2 artifact)
* Purpose : adapt the classifier to local dataset specificity
*/
process IMPORT_REFSEQ {
    label 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/0_Classifier", mode: 'copy'

    input:
        path(reads_file)

    output:
        path("${params.db}.qza")

    script:
    """
    qiime tools import \
        --type FeatureData[Sequence] \
        --input-path ${reads_file} \
        --output-path "${params.db}.qza"
    """
}

/*
* Taxonomy import step
* Input   : taxonomy file in TSV format
* Output  : QIIME2 taxonomy artifact (.qza)
* Purpose : prepare taxonomic annotations for classifier training
*/
process IMPORT_TAXA {
    label 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/0_Classifier", mode: 'copy'

    input:
        path(taxa_file)

    output:
        path("${params.db}_tax.qza")

    script:
    """
    qiime tools import \
        --type FeatureData[Taxonomy] \
        --input-format HeaderlessTSVTaxonomyFormat \
        --input-path ${taxa_file} \
        --output-path "${params.db}_tax.qza"
    """
}

/*
* Naive Bayes classifier training
* Input   : reference sequences + taxonomy artifact
* Output  : trained QIIME2 classifier (.qza)
* Purpose : enable taxonomic assignment of ASVs/reads
*/
process GENERATE_CLASSIFIER_BAYES {
    label 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/0_Classifier", mode: 'copy'

    input:
        path(classifier_reads)
        path(classifier_taxa)

    output:
        path("${params.db}_classifier.qza")

    script:
    """
    qiime feature-classifier fit-classifier-naive-bayes \
        --i-reference-reads ${classifier_reads} \
        --i-reference-taxonomy ${classifier_taxa} \
        --o-classifier "${params.db}_classifier.qza"
    """
}


// -----------------------------------------------------------------------------
/*
* Reads quality control
* Input   : FASTQ files (R1 or R1/R2)
* Output  : FastQC reports (HTML + ZIP)
* Purpose : assess sequencing quality before or after downstream processing
*/
process QC_FASTQC {
    label 'maxforks_high', 'fastqc'
    publishDir "${params.result}/0_FastQC/${read_type}", mode: 'copy'

    input:
        val(read_type)
        tuple val(sample_id), 
            val(r1), 
            val(r2)

    output:
        tuple val(sample_id), 
            path("*.zip"), 
            emit: zip_files
        tuple val(sample_id), 
            path("*.html"), 
            emit: html_files

    script:
    def inputs = params.paired_end ?
        "${r1} ${r2}" :
        "${r1}"

    """
    fastqc \
        ${inputs} \
        --threads ${task.cpus} \
        --outdir ./       
    """
}

/*
* Aggregated quality control report
* Input   : collection of FastQC reports (ZIP files)
* Output  : MultiQC HTML report
* Purpose : provide a global overview of sequencing quality
*/
process QC_MULTIQC {
    label 'multiqc'
    publishDir "${params.result}/0_FastQC", mode: 'copy'

    input:
        val(read_type)
        path(fastqc_zip)

    output:
        path("${read_type}_multiQC_report.html")

    script:
    """
    multiqc ${fastqc_zip} \
        --filename "${read_type}_multiQC_report.html" \
        --force
    """
}


// -----------------------------------------------------------------------------
/*
* Paired-end reads filtering/trimming step
* Input   : R1 and R2 FASTQ files per sample
* Output  : trimmed paired FASTQ files
* Purpose : adapter trimming + quality filtering + length filtering
*/
process TRIM_FASTP {
    label 'maxforks_mid', 'mem_low', 'cpus_low', 'fastp'
    publishDir "${params.result}/dev/0-1_Trimmed", mode: 'copy'

    input:
        tuple val(sample_id), 
            val(r1), 
            val(r2)

    output:
        tuple val(sample_id),
            path("${sample_id}_trimR1.fastq.gz"),
            path("${sample_id}_trimR2.fastq.gz")
        
    script:
    def adapters = params.adapters ? 
        "--adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT" : 
        "--disable_adapter_trimming"
    
    def r1_out = "${sample_id}_trimR1.fastq.gz"
    def r2_out = "${sample_id}_trimR2.fastq.gz"
    def io_opts = params.paired_end ?
        "-i ${r1} -I ${r2} -o ${r1_out} -O ${r2_out}" :
        "-i ${r1} -o ${r1_out}"

    """
    fastp \
        ${io_opts} \
        --qualified_quality_phred ${params.min_quality} \
        --length_required ${params.min_length} \
        --thread ${task.cpus} \
        ${adapters}
    """
}


// -----------------------------------------------------------------------------
/*
* Taxonomic classification using Kraken2
* Input   : paired-end FASTQ files (R1, R2)
* Output  : Kraken2 standard report file or MPA-style taxonomic profile
* Purpose : rapid k-mer based taxonomic assignment for quality control
*/
process ASSIGN_KRAKEN2 {
    label 'maxforks_low', 'mem_high', 'cpus_high', 'kraken2'
    publishDir "${params.result}/1_Kraken2", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(r1), 
            path(r2)

    output:
        tuple val(sample_id), 
            path("${sample_id}.${params.format_mpa ? 'mpa' : 'report'}")

    script:
    def output_format = params.format_mpa ? 
        "--use-mpa-style --report ${sample_id}.mpa" : 
        "--report ${sample_id}.report"

    """
    kraken2 \
        --db "${params.kraken2_db}" \
        --paired \
        --memory-mapping \
        --classified-out "${sample_id}#.fastq" \
        --output "${sample_id}.out" \
        ${output_format} \
        "${r1}" "${r2}" \
        --threads ${task.cpus}
    """
}

/*
* Format Kraken2 output for visualisation
* Input   : MPA-style taxonomic profile
* Output  : results formatted (.tsv), with no double count
* Purpose : explore full taxonomic composition from flattened taxonomy
*/
process MPA_MODIF {
    label 'maxforks_mid', 'cpus_mid', 'python'
    publishDir "${params.result}/dev/1_Kraken2", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(mpa)

    output:
        tuple val(sample_id), 
            path("${sample_id}_mpaModif.tsv")
    
    script:
    """
    qiime2_amplicons_mpa_modified.py ${mpa} ${sample_id}_mpaModif.tsv
    """
}

/*
* Krona visualisation from Kraken2 MPA-style report formatted
* Input   : Kraken2 results formatted (.tsv)
* Output  : interactive Krona HTML visualisation
* Purpose : explore full taxonomic composition from flattened taxonomy
*/
process MPA_TO_KRONA {
    label 'maxforks_mid', 'cpus_mid', 'krona'
    publishDir "${params.result}/1_Kraken2", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(krona_input)

    output:
        tuple val(sample_id), 
            path("${sample_id}_allKrona.html")

    script:
    """
    ktImportText ${krona_input} -o ${sample_id}_allKrona.html
    """
}

/*
* Total reads count recovery from FASTQ
* Input   : FASTQ files (R1, R2)
* Output  : total number of reads 
* Purpose : keep the information for plotting later
*/
process COUNT_FASTQ_READS {
    label 'maxforks_high', 'seqkit'
    publishDir "${params.result}/dev/1_Kraken2", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(r1), 
            path(r2)

    output:
        tuple val(sample_id), 
            path("${sample_id}_totalreads.txt"), 
            emit: kraken
        tuple val(sample_id), 
            path("${sample_id}_totalreads.txt"), 
            path(r1), 
            path(r2),
            emit: qiime

    script:
    """
    seqkit stats -T ${r1} > stats.tsv

    awk -F '\\t' 'NR==2 {gsub(/,/, "", \$4); print \$4}' stats.tsv \
        > ${sample_id}_totalreads.txt

    awk -F '\\t' 'NR==2 {gsub(/,/, "", \$5); print \$5}' stats.tsv \
    > ${sample_id}_totalbases.txt
    """
}

/*
* Family-level abundance barplot from Kraken2 MPA report
* Input   : MPA-style taxonomic profile
* Output  : TSV table + barplot (top 15 families)
* Purpose : clean visualisation of dominant bacterial families
*/
process MPA_FAMILY_BARPLOT {
    label 'maxforks_mid', 'cpus_mid', 'python'

    publishDir "${params.result}/dev/1_Kraken2", mode: 'copy',
        pattern: "*_familyBarplot.tsv"
    publishDir "${params.result}/1_Kraken2", mode: 'copy',
        pattern: "*_familyBarplot.png"

    input:
        tuple val(sample_id), 
            path(mpa_modif), 
            path(total_reads)

    output:
        tuple val(sample_id),
            path("${sample_id}_familyBarplot.tsv"),
            path("${sample_id}_familyBarplot.png")

    script:
    """
    total=\$(cat ${total_reads} | head -n 1)

    qiime2_amplicons_mpa_family_barplot.py \
        ${mpa_modif} \
        \$total \
        ${sample_id}_familyBarplot.tsv \
        ${sample_id}_familyBarplot.png
    """
}


// -----------------------------------------------------------------------------
/*
* Generate TSV manifest based on params.paired_end = True or not
* Input   : tuples with sample_id, Illumina R1 and R2 (optionnal)
* Output  : TSV manifest for this sample_id
* Purpose : generate input for QIIME2 import
* Note    : FastqManifestPhred33V2 manifest
*/
process GENERATE_MANIFEST {
    label 'maxforks_high', 'qiime'
    publishDir "${params.result}/dev/2_Qiime2", mode: 'copy'

    input:
        tuple val(sample_id), 
            val(r1), 
            val(r2), 
            val(reads_learn)

    output:
        tuple val(sample_id), 
            path("${sample_id}_manifest.tsv"), 
            val(reads_learn)

    script:
    """
    if [ "${params.paired_end}" = "true" ]; then
        printf "sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n" > ${sample_id}_manifest.tsv
        printf "%s\t%s\t%s\n" "${sample_id}" "${r1}" "${r2}" >> ${sample_id}_manifest.tsv
    else
        printf "sample-id\tabsolute-filepath\n" > ${sample_id}_manifest.tsv
        printf "%s\t%s\n" "${sample_id}" "${r1}" >> ${sample_id}_manifest.tsv
    fi
    """
}

/*
* Generate TSV manifest for SE or PE data (params.paired_end)
* Input   : list of TSV manifests
* Output  : TSV manifest for all sample_id
* Purpose : generate input for QIIME2 import
* Note    : FastqManifestPhred33V2 manifest
*/
process GENERATE_MANIFEST_ALL {
    label 'qiime'
    publishDir "${params.result}/dev/2_Qiime2", mode: 'copy'

    input:
        path(manifests)
        val(min_reads_learn)

    output:
        tuple val("All-samples"), 
            path("All-samples_manifest.tsv"), 
            val(min_reads_learn)

    script:
    def header = params.paired_end ? 
        "sample-id\tforward-absolute-filepath\treverse-absolute-filepath" : 
        "sample-id\tabsolute-filepath"

    """
    echo -e "${header}" > All-samples_manifest.tsv

    for f in ${manifests}; do
        tail -n +2 "\$f" >> All-samples_manifest.tsv
    done
    """
}


// -----------------------------------------------------------------------------
/*
* Import data into QIIME2 for SE or PE data (params.paired_end)
* Input   : TSV file with path to Illumina R1 and R2 files (manifest)
* Output  : QIIME2 artifact (.qza)
* Purpose : prepare data for denoising
*/
process IMPORT_MANIFEST {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/2_Qiime2", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(manifest), 
            val(reads_learn)

    output:
        tuple val(sample_id), 
            path("${sample_id}_demux.qza"), 
            val(reads_learn)

    script:
    def type = params.paired_end ? 
        "SampleData[PairedEndSequencesWithQuality]" : 
        "SampleData[SequencesWithQuality]"
    def format = params.paired_end ? 
        "PairedEndFastqManifestPhred33V2" : 
        "SingleEndFastqManifestPhred33V2"

    """
    qiime tools import \
        --input-path ${manifest} \
        --output-path ${sample_id}_demux.qza \
        --type "${type}" \
        --input-format "${format}"
    """
}

/*
* Generate demultiplexing summary
* Input   : imported QIIME2 artifact (.qza)
* Output  : plot .qzv with information about Qiime2 demultiplexing
* Purpose : generate quality plots (QC analysis)
*/
process QC_DEMUX {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/2_Classification/tmp", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(demux), 
            val(reads_learn)

    output:
        tuple val(sample_id), 
            path("${sample_id}_demux.qzv")

    script:
    """
    qiime demux summarize \
        --i-data ${demux} \
        --o-visualization ${sample_id}_demux.qzv
    """
}


// -----------------------------------------------------------------------------
/*
* Denoising by DADA2 for 23S–5S amplicons
* Input   : imported QIIME2 artifact (.qza)
* Output  : feature table and representative sequences (.qza)
* Purpose : denoise and generate ASVs
*/
process DENOISE_DADA2 {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/3_Dada2-ASVs", mode: 'copy'
    errorStrategy 'ignore'

    input:
        tuple val(sample_id), 
            path(demux), 
            val(reads_learn)

    output:
        tuple val(sample_id), 
            path("${sample_id}_table-dada2.qza"), 
            emit: table_dada2
        tuple val(sample_id), 
            path("${sample_id}_stats-dada2.qza"), 
            emit: stats_dada2
        tuple val(sample_id), 
            path("${sample_id}_rep-seqs-dada2.qza"), 
            emit: rep_dada2

    script:
    def type = params.paired_end ? 
        "denoise-paired" : 
        "denoise-single"
    def trunc = params.paired_end ?
        "--p-trunc-len-f ${params.trunc_len_f} --p-trunc-len-r ${params.trunc_len_r}" :
        "--p-trunc-len ${params.trunc_len_f}"

    """
    qiime dada2 ${type} \
        --i-demultiplexed-seqs ${demux} \
        ${trunc} \
        --p-min-fold-parent-over-abundance ${params.fold_parents} \
        --p-n-reads-learn ${reads_learn} \
        --p-n-threads ${task.cpus} \
        --o-representative-sequences ${sample_id}_rep-seqs-dada2.qza \
        --o-table ${sample_id}_table-dada2.qza \
        --o-denoising-stats ${sample_id}_stats-dada2.qza \
        --verbose
    """
}

/*
* DADA2 denoising metadata QC report
* Input   : DADA2 summary statistics artifact
* Output  : QIIME2 visualization (.qzv) of denoising stats
* Purpose : assess read filtering, error correction, and denoising performance
*/
process QC_DADA2_META {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/2_Classification/tmp", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(stats_dada2)

    output:
        tuple val(sample_id), 
            path("${sample_id}_stats-dada2.qzv")

    script:
    """
    qiime metadata tabulate \
        --m-input-file ${stats_dada2} \
        --o-visualization ${sample_id}_stats-dada2.qzv
    """
}

/*
* Feature table summary QC
* Input   : feature table generated by DADA2/Vsearch
* Output  : QIIME2 visualization of feature table statistics
* Purpose : evaluate sequencing depth distribution and sample composition
*/
process QC_TABLE {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/2_Classification/tmp", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(table)

    output:
        tuple val(sample_id), 
            path("${sample_id}_table.qzv")

    script:
    """
    qiime feature-table summarize \
        --i-table ${table} \
        --o-visualization ${sample_id}_table.qzv
    """
}

/*
* Representative sequences QC visualization
* Input   : representative sequences from DADA2/Vsearch
* Output  : QIIME2 visualization of sequence distribution
* Purpose : inspect sequence diversity and representative ASVs / sequences
*/
process QC_REPSEQ {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/2_Classification/tmp", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(rep_seqs)

    output:
        tuple val(sample_id), 
            path("${sample_id}_rep-seqs.qzv")

    script:
    """
    qiime feature-table tabulate-seqs \
        --i-data ${rep_seqs} \
        --o-visualization ${sample_id}_rep-seqs.qzv
    """
}

/*
 * Prepare sequences for taxonomic classification without DADA2
 * Input   : demultiplexed QIIME2 artifact (.qza)
 * Output  : representative sequences (.qza)
 * Purpose : convert raw reads into FeatureData[Sequence]
 */
process PREPARE_CLASSIFIER_SEQUENCES {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/3_VSearch-RepSeqs", mode: 'copy'

    input:
        tuple val(sample_id),
              path(demux),
              val(reads_learn)

    output:
        tuple val(sample_id),
              path("${sample_id}_table.qza"),
              emit: table
        tuple val(sample_id),
              path("${sample_id}_rep-seqs.qza"),
              emit: rep_seqs

    script:
    if (params.paired_end) {
        """
        qiime vsearch merge-pairs \
            --i-demultiplexed-seqs ${demux} \
            --p-truncqual ${params.trunc_qual} \
            --p-minovlen ${params.min_overlap} \
            --p-maxdiffs ${params.max_diffs} \
            --p-minmergelen ${params.min_mergelenght} \
            --p-threads ${task.cpus} \
            --o-merged-sequences ${sample_id}_joined.qza \
            --o-unmerged-sequences ${sample_id}_unmerged.qza \
            --verbose

        qiime vsearch dereplicate-sequences \
            --i-sequences ${sample_id}_joined.qza \
            --o-dereplicated-sequences ${sample_id}_rep-seqs.qza \
            --o-dereplicated-table ${sample_id}_table.qza \
            --verbose
        """
    } else {
        """
        qiime vsearch dereplicate-sequences \
            --i-sequences ${demux} \
            --o-dereplicated-sequences ${sample_id}_rep-seqs.qza \
            --o-dereplicated-table ${sample_id}_table.qza \
            --verbose
        """
    }
}


// -----------------------------------------------------------------------------
/*
* Taxonomic classification with Bayes classifier
* Input   : representative sequences
* Output  : taxonomy artifact + status file
* Purpose : assign taxonomy using pre-trained classifier
*/
process SKLEARN_CLASSIFIER {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/4_Classification", mode: 'copy'

    input:
        path(classifier)
        tuple val(sample_id), 
            path(rep_dada2)

    output:
        tuple val(sample_id), 
            path("${sample_id}_taxonomySklearn.qza"), 
            path("${sample_id}_statusSklearn.txt"), 
            emit: taxonomy

    script:
    """
    set +e

    qiime feature-classifier classify-sklearn \
        --p-n-jobs ${task.cpus} \
        --p-confidence ${params.sklearn_confidence} \
        --i-classifier ${classifier} \
        --i-reads ${rep_dada2} \
        --o-classification "${sample_id}_taxonomySklearn.qza"
        
    status=\$?

    if [ \$status -ne 0 ]; then
        echo "TECH_FAIL" > ${sample_id}_statusSklearn.txt
        touch "${sample_id}_taxonomySklearn.qza"
        exit 0
    fi

    # Content check
    qiime tools export \
        --input-path "${sample_id}_taxonomySklearn.qza" \
        --output-path tmp_export

    if [ ! -s tmp_export/taxonomy.tsv ] || [ \$(wc -l < tmp_export/taxonomy.tsv) -le 1 ]; then
        echo "NO_HIT" > ${sample_id}_statusSklearn.txt
    else
        echo "OK" > ${sample_id}_statusSklearn.txt
    fi
    """
}

/*
* Taxonomic classification with Blast
* Input   : representative sequences + reference database
* Output  : taxonomy assignment (qza) + status file
* Purpose : assign taxonomy using Blast consensus classifier
*/
process BLAST_CLASSIFIER {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/4_Classification", mode: 'copy'

    input:
        path(reads)
        path(taxa)
        tuple val(sample_id), 
            path(rep_dada2)

    output:
        tuple val(sample_id), 
            path("${sample_id}_taxonomyBlast.qza"), 
            path("${sample_id}_statusBlast.txt"), 
            emit: taxonomy
        path("${sample_id}_resultsBlast.qza")

    script:
    """
    set +e

    qiime feature-classifier classify-consensus-blast \
        --i-query ${rep_dada2} \
        --i-reference-reads ${reads} \
        --i-reference-taxonomy ${taxa} \
        --p-perc-identity ${params.blast_identity} \
        --p-maxaccepts ${params.blast_maxaccepts} \
        --p-query-cov ${params.blast_query_cov} \
        --p-strand both \
        --p-num-threads ${task.cpus} \
        --o-classification "${sample_id}_taxonomyBlast.qza" \
        --o-search-results "${sample_id}_resultsBlast.qza"

    status=\$?

    if [ \$status -ne 0 ]; then
        echo "TECH_FAIL" > ${sample_id}_statusBlast.txt
        touch "${sample_id}_taxonomyBlast.qza"
        touch "${sample_id}_resultsBlast.qza"
        exit 0
    fi

    # Content check
    qiime tools export \
        --input-path "${sample_id}_taxonomyBlast.qza" \
        --output-path tmp_export

    if [ ! -s tmp_export/taxonomy.tsv ] || [ \$(wc -l < tmp_export/taxonomy.tsv) -le 1 ]; then
        echo "NO_HIT" > ${sample_id}_statusBlast.txt
    else
        echo "OK" > ${sample_id}_statusBlast.txt
    fi
    """
}

/*
* Taxonomic classification with Vsearch
* Input   : representative sequences + reference database
* Output  : taxonomy assignment (qza) + status file
* Purpose : assign taxonomy using vsearch consensus classifier
*/
process VSEARCH_CLASSIFIER {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/4_Classification", mode: 'copy'

    input:
        path(reads)
        path(taxa)
        tuple val(sample_id), 
            path(rep_dada2)

    output:
        tuple val(sample_id),
            path("${sample_id}_taxonomyVsearch.qza"),
            path("${sample_id}_statusVsearch.txt"), 
            emit: taxonomy
        path("${sample_id}_resultsVsearch.qza")

    script:
    """
    set +e

    qiime feature-classifier classify-consensus-vsearch \
        --i-query ${rep_dada2} \
        --i-reference-reads ${reads} \
        --i-reference-taxonomy ${taxa} \
        --p-perc-identity ${params.vsearch_identity} \
        --p-maxaccepts ${params.vsearch_maxaccepts} \
        --p-query-cov ${params.vsearch_query_cov} \
        --p-strand both \
        --p-threads ${task.cpus} \
        --o-classification "${sample_id}_taxonomyVsearch.qza" \
        --o-search-results "${sample_id}_resultsVsearch.qza"

    status=\$?

    if [ \$status -ne 0 ]; then
        echo "TECH_FAIL" > ${sample_id}_statusVsearch.txt
        touch "${sample_id}_taxonomyVsearch.qza"
        touch "${sample_id}_resultsVsearch.qza"
        exit 0
    fi

    # Export check
    qiime tools export \
        --input-path "${sample_id}_taxonomyVsearch.qza" \
        --output-path tmp_export

    if [ ! -s tmp_export/taxonomy.tsv ] || [ \$(wc -l < tmp_export/taxonomy.tsv) -le 1 ]; then
        echo "NO_HIT" > ${sample_id}_statusVsearch.txt
    else
        echo "OK" > ${sample_id}_statusVsearch.txt
    fi
    """
}

/*
* Taxonomic classification filtering
* Input   : taxonomy artifact
* Output  : taxonomy artifact
* Purpose : focus on the taxa of interest
*/
process TAXA_FILTERING {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    publishDir "${params.result}/dev/4_Classification", mode: 'copy'

    input:
        tuple val(sample_id), 
            path(taxa_classified), 
            path(table_dada2)

    output:
        tuple val(sample_id),
            path(taxa_classified),
            path("${sample_id}_filtTable.qza"),
            path("${sample_id}_statusFilter.txt")

    script:
    """
    set +e

    qiime taxa filter-table \
        --i-table ${table_dada2} \
        --i-taxonomy ${taxa_classified} \
        --p-include '_' \
        --o-filtered-table ${sample_id}_filtTable.qza

    status=\$?

    if [ \$status -ne 0 ]; then
        echo "EMPTY" > ${sample_id}_statusFilter.txt
        touch "${sample_id}_filtTable.qza"
        exit 0
    else
        echo "OK" > ${sample_id}_statusFilter.txt
    fi
    """
}

/*
* Taxonomic classification overview
* Input   : DADA2 feature table + taxonomic assignments
* Output  : taxonomic barplot visualization (.qzv)
* Purpose : evaluate community composition
*/
process QC_CLASSIFICATION {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    
    publishDir "${params.result}/2_Classification/filt", mode: 'copy',
        pattern: "*filtBarplot.qzv"
    publishDir "${params.result}/2_Classification/init", mode: 'copy',
        pattern: "*initBarplot.qzv"

    input:
        val(results_type)
        tuple val(sample_id), 
            path(taxa_classified), 
            path(table_dada2)

    output:
        tuple val(sample_id), 
            path("${sample_id}_${results_type}Barplot.qzv")

    script:
    """
    qiime taxa barplot \
        --i-table ${table_dada2} \
        --i-taxonomy ${taxa_classified} \
        --o-visualization "${sample_id}_${results_type}Barplot.qzv"
    """
}

/*
* Export QIIME2 taxonomy artifact for downstream processing
* Input   : taxonomic assignments
* Output  : max level taxonomy (.txt)
* Purpose : extract taxonomy and compute the maximum depth
*           to safely parameterize Krona (--p-level)
*/
process KRONA_TAXA_LEVEL{
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'

    input:
        tuple val(sample_id), 
            path(taxa_classified)

    output:
        tuple val(sample_id), 
            path("${sample_id}_maxLevel.txt")

    script:
    """
    set -euo pipefail

    EXPORT_DIR=${sample_id}_export
    mkdir -p \$EXPORT_DIR

    # Export taxonomy from QIIME2 artifact
    qiime tools export \
        --input-path ${taxa_classified} \
        --output-path \$EXPORT_DIR

    # Direct path (known structure for FeatureData[Taxonomy])
    TAX_FILE=\$EXPORT_DIR/taxonomy.tsv

    # Compute max depth
    awk -F '\\t' '
    NR > 1 {
        n = split(\$2, a, ";")
        count = 0
        for (i = 1; i <= n; i++) {
            if (a[i] != "") count++
        }
        if (count > max) max = count
    }
    END {
        if (max < 1) max = 1
        print max
    }' \$TAX_FILE > ${sample_id}_maxLevel.txt
    """
}

/*
* Taxonomic classification overview
* Input   : DADA2 feature table + taxonomic assignments
* Output  : interactive Krona plot (.qzv)
* Purpose : explore hierarchical taxonomic abundance
*/
process KRONA_CLASSIFICATION {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    
    publishDir "${params.result}/2_Classification/filt", mode: 'copy',
        pattern: "*filtKrona.qzv"
    publishDir "${params.result}/2_Classification/init", mode: 'copy',
        pattern: "*initKrona.qzv"

    input:
        val(results_type)
        tuple val(sample_id), 
            path(taxa_classified), 
            path(table_dada2), 
            path(maxlevel)

    output:
        tuple val(sample_id), 
            path("${sample_id}_${results_type}Krona.qzv")

    script:
    """
    max=\$(awk 'NR==1{print \$1}' ${maxlevel})

    qiime krona collapse-and-plot \
        --i-table ${table_dada2} \
        --i-taxonomy ${taxa_classified} \
        --o-krona-plot ${sample_id}_${results_type}Krona.qzv \
        --p-level \$max
    """
}

/*
* Taxonomic classification overview in HTML
* Input   : interactive Krona plot (.qzv)
* Output  : interactive Krona plot (.html)
* Purpose : explore hierarchical taxonomic abundance
*/
process KRONA_TO_HTML {
    label 'maxforks_mid', 'mem_mid', 'cpus_mid', 'qiime'
    
    publishDir "${params.result}", mode: 'copy',
        pattern: "*initKrona*"
    publishDir "${params.result}/2_Classification", mode: 'copy',
        pattern: "*filtKrona*"

    input:
        val(results_type)
        tuple val(sample_id), 
            path(krona_qzv)

    output:
        tuple val(sample_id),
            path("${sample_id}_${results_type}KronaHTML")

    script:
    """
    qiime tools export \
        --input-path ${krona_qzv} \
        --output-path "${sample_id}_${results_type}KronaHTML"
    """
}
// ${params.result}/2_Classification removed for filt to highlight the result
// Warning : may become unreadable if `all_in_one` is set to `false`

/*
* Identify negative samples after filtering
* Input   : initial HTML directory and filtered HTML directory
* Output  : *_STATUS.tsv
* Purpose : identify samples in the initial directory but not in the filtered one
*/
process IDENTIFY_NEGATIVE_SAMPLES {
    label 'python'
    publishDir "${params.result}", mode: 'copy'
    
    input:
        tuple val(sample_id),
            path(init_html),
            val(filt_html)

    output:
        path("${sample_id}_STATUS.tsv")

    script:
    """
    # List TXT filenames from the initial directory
    ls "${init_html}"/*.txt \
        | cut -f 2 -d "/" \
        | sed "s/\\.txt\$//" \
        | sort > init_samples.txt

    # List TXT filenames from the filtered directory, if available
    if [ "${filt_html}" != "None" ]; then
        find "${filt_html}" -maxdepth 1 -type f -name '*.txt' \
            -printf '%f\\n' \
            | sed 's/\\.txt\$//' \
            | sort > filt_samples.txt
    else
        touch filt_samples.txt
    fi

    sort -o init_samples.txt init_samples.txt
    sort -o filt_samples.txt filt_samples.txt

    # Generate the status table
    printf 'SAMPLES\tSTATUS\n' > "${sample_id}_STATUS.tsv"
    {
        comm -23 init_samples.txt filt_samples.txt \
            | awk '{print \$0 "\tUndetermined"}'

        comm -12 init_samples.txt filt_samples.txt \
            | awk '{print \$0 "\tPositive"}'
    } | sort >> "${sample_id}_STATUS.tsv"
    """
}
// ${params.result}/2_Classification removed to highlight the result
// Warning : may become unreadable if `all_in_one` is set to `false`


// -----------------------------------------------------------------------------
/*
* Information about Software used for analysis
* Input   : all params.values
* Output  : software version (txt)
* Purpose : save the information about software version
*/
process CREATE_INFO {
    label 'qiime'

    input:
        val(pipeline_version)
        val(input_dir)
        val(result_dir)
        val(suffix)

        val(paired_end)
        val(all_in_one)
        val(adapters)
        val(denoising)

        val(min_quality)
        val(min_length)

        val(trim_left_f)
        val(trim_left_r)
        val(trunc_len_f)
        val(trunc_len_r)
        val(reads_learn)
        val(fold_parents)

        val(trunc_qual)
        val(min_overlap)
        val(max_diffs)
        val(min_mergelenght)

        val(db)
        val(reads)
        val(taxa)

        val(sklearn_confidence)
        val(blast_identity)
        val(blast_maxaccepts)
        val(blast_query_cov)
        val(vsearch_identity)
        val(vsearch_maxaccepts)
        val(vsearch_query_cov)
        val(classifier)
        
        val(kraken_db)

    output:
        path("pipeline_${suffix}.txt")

    script:
    """
    qiime2_amplicons_create_info.sh \
        "${pipeline_version}" \
        "${input_dir}" \
        "${result_dir}" \
        "${suffix}" \
        "${paired_end}" \
        "${all_in_one}" \
        "${adapters}" \
        "${denoising}" \
        "${min_quality}" \
        "${min_length}" \
        "${trim_left_f}" \
        "${trim_left_r}" \
        "${trunc_len_f}" \
        "${trunc_len_r}" \
        "${reads_learn}" \
        "${fold_parents}" \
        "${trunc_qual}" \
        "${min_overlap}" \
        "${max_diffs}" \
        "${min_mergelenght}" \
        "${db}" \
        "${reads}" \
        "${taxa}" \
        "${sklearn_confidence}" \
        "${blast_identity}" \
        "${blast_maxaccepts}" \
        "${blast_query_cov}" \
        "${vsearch_identity}" \
        "${vsearch_maxaccepts}" \
        "${vsearch_query_cov}" \
        "${classifier}" \
        "${kraken_db}"
    """
}

process FASTQC_INFO {
    label 'fastqc'

    input:
        path(file) 

    output: 
        path("fastqc_${params.suffix}.txt")

    script:
    """
    software_track_file="fastqc_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "FASTQC VERSION" >> \$software_track_file
    fastqc --version >> \$software_track_file || true
    """
}

process MULTIQC_INFO {
    label 'multiqc'

    input:
        path(file)

    output: 
        path("multiqc_${params.suffix}.txt")

    script:
    """
    software_track_file="multiqc_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "MULTIQC VERSION" >> \$software_track_file
    multiqc --version >> \$software_track_file || true
    """
}

process SEQKIT_INFO {
    label 'seqkit'

    input:
        path(file) 

    output: 
        path("seqkit_${params.suffix}.txt")

    script:
    """
    software_track_file="seqkit_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "SEQKIT VERSION" >> \$software_track_file
    seqkit version >> \$software_track_file || true
    """
}

process KRAKEN2_INFO {
    label 'kraken2'

    input:
        path(file) 

    output: 
        path("kraken2_${params.suffix}.txt")

    script:
    """
    software_track_file="kraken2_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "KRAKEN2 VERSION" >> \$software_track_file
    kraken2 --version >> \$software_track_file || true
    """
}

process PYTHON_INFO {
    label 'python'

    input:
        path(file) 

    output: 
        path("python_${params.suffix}.txt")

    script:
    """
    software_track_file="python_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "PYTHON PACKAGES VERSION" >> \$software_track_file
    python3 --version >> \$software_track_file || true
    python3 -c "import numpy, pandas, matplotlib; \
        print('numpy=='+numpy.__version__); \
        print('pandas=='+pandas.__version__); \
        print('matplotlib=='+matplotlib.__version__)" \
        >> \$software_track_file || true
    """
}

process KRONA_INFO {
    label 'krona'

    input:
        path(file) 

    output: 
        path("krona_${params.suffix}.txt")

    script:
    """
    software_track_file="krona_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "KRONA VERSION" >> \$software_track_file
    ktImportText 2>&1 | grep -oE 'KronaTools [0-9.]+' | awk '{print \$2}' >> \$software_track_file
    """
}

process QIIME_INFO {
    label 'qiime'

    input:
        path(file)

    output: 
        path("qiime_${params.suffix}.txt")

    script:
    """
    software_track_file="qiime_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "QIIME2" >> \$software_track_file
    qiime info >> \$software_track_file || true

    echo "" >> \$software_track_file

    echo "KRONA VERSION" >> \$software_track_file
    qiime krona --version >> \$software_track_file
    """
}

process FASTP_INFO {
    label 'fastp'

    input:
        path(file)

    output: 
        path("fastp_${params.suffix}.txt")

    script:
    """
    software_track_file="fastp_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "FASTP VERSION" >> \$software_track_file
    fastp --version >> \$software_track_file || true
    """
}

process PUBLISH_INFO {
    label 'qiime'
    publishDir "${params.result}", mode: 'copy'

    input:
        path(file)

    output: 
        path("softwaresTrackfile_${params.suffix}.txt")

    script:
    """
    software_track_file="softwaresTrackfile_${params.suffix}.txt"
    cat $file > \$software_track_file
    """
}