#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Processes for workflow_strain_comparison.nf


// -----------------------------------------------------------------------------
/*
* Find FASTA assemblies
* Input   : metadata table
* Output  : metadata with FASTA file path
* Purpose : recursively locate the most recent FASTA assembly for each sample
*/
process FIND_FASTA {
    label 'cpus_low', 'python'

    input:
        path(metadata)

    output:
        path("metadata_fasta.tsv"), emit: tmppath
        path("RealPath_metadata_fasta.tsv"), emit: realpath

    script:
    def fasta_prefix = params.fasta_prefix ?: false
    def fasta_suffix = params.fasta_suffix ?: false
    def fasta_ext = params.fasta_ext ?: false

    def prefix_arg = (
        fasta_prefix instanceof List
        ? fasta_prefix.join(" ")
        : fasta_prefix.toString()
    )

    def suffix_arg = (
        fasta_suffix instanceof List
        ? fasta_suffix.join(" ")
        : fasta_suffix.toString()
    )

    def ext_arg = (
        fasta_ext instanceof List
        ? fasta_ext.join(" ")
        : fasta_ext.toString()
    )

    """
    strain_comparison_find_fasta.py \
        --metadata ${metadata} \
        --output metadata_fasta.tsv \
        --copy ${params.input} \
        --directories ${params.path_fasta.join(' ')} \
        --prefix ${prefix_arg} \
        --suffix ${suffix_arg} \
        --extensions ${ext_arg}
    """
}

/*
* Find paired FASTQ files
* Input   : metadata table
* Output  : metadata table with READS_1 and READS_2 paths
* Purpose : recursively locate the most recent FASTQ R1/R2 files for each sample
*/
// NB: file DEBUG.log created by script.py to debug a specific ID
process FIND_FASTQ {
    label 'cpus_low', 'python'

    input:
        path(metadata)

    output:
        path("metadata_fastq.tsv"), emit: tmppath
        path("RealPath_metadata_fastq.tsv"), emit: realpath

    script:
    def fastq_prefix = params.fastq_prefix ?: false
    def fastq_suffix = params.fastq_suffix ?: false
    def fastq_ext = params.fastq_ext ?: false

    def prefix_arg = (
        fastq_prefix instanceof List
        ? fastq_prefix.join(" ")
        : fastq_prefix.toString()
    )

    def suffix_arg = (
        fastq_suffix instanceof List
        ? fastq_suffix.join(" ")
        : fastq_suffix.toString()
    )

    def ext_arg = (
        fastq_ext instanceof List
        ? fastq_ext.join(" ")
        : fastq_ext.toString()
    )

    """
    strain_comparison_find_fastq.py \
        --metadata ${metadata} \
        --output metadata_fastq.tsv \
        --copy ${params.input} \
        --directories ${params.path_fastq.join(' ')} \
        --prefix ${prefix_arg} \
        --suffix ${suffix_arg} \
        --extensions ${ext_arg}
    """
}

/*
*Build two complete metadata tables
* Input   : two FASTA metadata tables and two FASTQ metadata tables
* Output  : Metadata-tracking and Metadata tables
* Purpose : merge FASTA and FASTQ search results into two independent metadata tables (real and temporary paths)
*/
process BUILD_METADATA {
    label 'cpus_low', 'python'

    publishDir "${params.result}/LOGS", mode: 'copy',
        pattern: "*.log"
    publishDir "${params.result}/dev/Summary", mode: 'copy',
        pattern: "Metadata_${params.suffix}.tsv"

    input:
        path(fasta_tmppath)
        path(fastq_tmppath)
        path(fasta_realpath)
        path(fastq_realpath)

    output:
        path("Metadata_${params.suffix}.tsv"), emit: metadata
        path("0_Metadata-tracking_${params.suffix}.log"), emit: tracking
        path("0_Metadata-warnings_${params.suffix}.log")

    script:
    """
    strain_comparison_build_metadata.py \
        --fasta "${fasta_realpath}" \
        --fastq "${fastq_realpath}" \
        --output "0_Metadata-tracking_${params.suffix}.log" \
        --new-fasta "${fasta_tmppath}" \
        --new-fastq "${fastq_tmppath}" \
        --new-output "Metadata_${params.suffix}.tsv" \
        --warnings "0_Metadata-warnings_${params.suffix}.log"
    """
}

/*
* Check input files availability
* Input   : metadata table with FASTA and FASTQ paths
* Output  : missing files table + FASTA-ready metadata + FASTQ-ready metadata
* Purpose : identify samples missing sequencing files and split metadata
*/
process CHECK_METADATA {
    label 'cpus_low', 'python'

    publishDir "${params.result}/LOGS", mode: 'copy',
        pattern: "*.log"

    input:
        path(metadata)

    output:
        path("0_Metadata-MISSING_${params.suffix}.log")
        path("Metadata_fasta.tsv"), emit: fasta
        path("Metadata_fastq.tsv"), emit: fastq
        path("Metadata_${params.suffix}.tsv"), emit: metadata

    script:
    """
    strain_comparison_check_metadata.py \
        --metadata "${metadata}" \
        --missing "0_Metadata-MISSING_${params.suffix}.log" \
        --fasta "Metadata_fasta.tsv" \
        --fastq "Metadata_fastq.tsv" \
        --new "Metadata_${params.suffix}.tsv"
    """
}

/*
* Anonymises a metadata table
* Input   : complete metadata table
* Output  : complete metadata table with anonymised column ID
* Purpose : enables samples to be anonymised for publication
*/
process ANONYMISED_METADATA {
    label 'cpus_low', 'python'

    publishDir "${params.result}/LOGS", mode: 'copy',
        pattern: "0_Metadata-tracking_${params.suffix}.log"
    publishDir "${params.result}/dev/Summary", mode: 'copy',
        pattern: "Metadata_${params.suffix}.tsv"

    input:
        path(metadata)
        path(tracking)

    output:
        path("Metadata_${params.suffix}.tsv"), emit: metadata
        path("0_Metadata-tracking_${params.suffix}.log"), emit: tracking

    script:
    """
    strain_comparison_anonymise_metadata.py \
        --metadata ${metadata} \
        --tracking ${tracking} \
        --metadata-out Metadata_${params.suffix}.tsv \
        --tracking-out 0_Metadata-tracking_${params.suffix}.log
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
    publishDir "${params.result}/dev/0-1_Trimmed/${comparison}", mode: 'copy'

    input:
        tuple val(sample_id),
            val(comparison),
            path(r1),
            path(r2)

    output:
        tuple val(sample_id),
            val(comparison),
            path("${sample_id}_trimR1.fastq.gz"),
            path("${sample_id}_trimR2.fastq.gz")
        
    script:
    def adapters = params.adapters ? 
        "--adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT" : 
        "--disable_adapter_trimming"

    """
    fastp \
        -i ${r1} \
        -I ${r2} \
        -o "${sample_id}_trimR1.fastq.gz" \
        -O "${sample_id}_trimR2.fastq.gz" \
        --qualified_quality_phred ${params.min_quality} \
        --length_required ${params.min_length} \
        --thread ${task.cpus} \
        ${adapters}
    """
}


// -----------------------------------------------------------------------------
/*
* Run Snippy variant calling
* Input   : sample FASTQ pair + comparison + reference
* Output  : Snippy result directory
* Purpose : call variants for each sample against its Comparison reference
*/
process SNP_SNIPPY {
    label 'maxforks_mid', 'mem_low', 'cpus_mid', 'snippy'

    publishDir "${params.result}/dev/1_Snippy-Intragroup", mode: "copy",
        pattern: "${comparison}/${sample_id}"

    input:
        tuple val(sample_id),
            val(comparison),
            path(reference),
            path(r1),
            path(r2)

    output:
        tuple val(sample_id),
            val(comparison),
            path(reference),
            path("${comparison}/${sample_id}"),
            emit: dir

    script:
    """
    mkdir -p ${comparison}
    
    snippy \
        --cpu ${task.cpus} \
        --reference ${reference} \
        --pe1 ${r1} \
        --pe2 ${r2} \
        --outdir "${comparison}/${sample_id}" \
        ${params.snippy_opts}
    """
}

/*
* Extract variant statistics from Snippy results and determine whether Snippy Core should be performed
* Input   : comparison identifier + reference + list of Snippy result directories
* Output  : comparison information + run_core flag file + variants summary TSV + comparison log
* Purpose : generate a per-sample variant summary and skip Snippy Core if only one sample or no variants are detected
*/
process NB_VARIANT_SNIPPY {
    label 'maxforks_mid', 'mem_low', 'cpus_mid', 'snippy'

    publishDir "${params.result}/1_SNPs-Intragroup/${comparison}", mode: "copy",
        pattern: "Summary_variants.tsv"
    publishDir "${params.result}/dev/Summary/${comparison}", mode: "copy",
        pattern: "Summary_variants.tsv"

    input:
        tuple val(comparison),
            path(reference),
            val(snippy_dir_list)

    output:
        tuple val(comparison),
            path("Summary_variants.tsv"), 
            emit: files
        path("Snippy_${comparison}.log"), emit: log
        path("run_core.txt"), emit: run

    script:
    def snippy_dirs_args = snippy_dir_list.collect {
        "\"${it}\""
    }.join(' ')

    """
    strain_comparison_variants_snp.py \
        --snippy-dirs ${snippy_dirs_args} \
        --variants-output Summary_variants.tsv \
        --run-core-output run_core.txt \
        --log-output "Snippy_${comparison}.log" \
        --comparison "${comparison}"
    """
}

/*
* Run Snippy-core comparison
* Input   : reference FASTA + Snippy result directories
* Output  : core SNP alignment
* Purpose : generate core SNP alignment between strains of the same Comparison group
*/
process SNP_SNIPPY_CORE {
    label 'maxforks_mid', 'mem_low', 'cpus_mid', 'snippy'

    publishDir "${params.result}/1_SNPs-Intragroup", mode: "copy",
        pattern: "*/*"
    publishDir "${params.result}/dev/Summary", mode: "copy",
        pattern: "*/core.txt"

    input:
        tuple val(comparison),
            path(reference),
            path(snippy_dir)

    output:
        tuple val(comparison),
            path("${comparison}/*"),
            emit: files
        tuple val(comparison),
            path(reference),
            path("${comparison}/core.full.aln"),
            path("${comparison}/core.txt"), 
            emit: coverage
        tuple val(comparison),
            path(reference),
            path("${comparison}/core.aln"), 
            emit: core_ali
        path("Snippy-core_${comparison}.log"), 
            emit: log

    script:
    """
    mkdir -p "${comparison}"

    touch "${comparison}/core.txt"
    touch "${comparison}/core.aln"
    touch "${comparison}/core.full.aln"
    touch "Snippy-core_${comparison}.log"

    snippy-core \
        --ref ${reference} \
        ${snippy_dir.join(' ')} > ${comparison}/core.log 2>&1 || true

    mv core.* "${comparison}/."

    if awk -F '\\t' 'NR>1 && \$5 != 0 {found=1} END {exit !found}' "${comparison}/core.txt"; then
        snippy-clean_full_aln "${comparison}/core.full.aln" > "${comparison}/core.clean.aln"
    elif [[ ! -s "${comparison}/core.aln" ]]; then
        echo -e "${comparison}\tNOT ENOUGH VARIANT" > "Snippy-core_${comparison}.log"
    fi
    """
}
// NB : snippy-core produces useful outputs on failure, so capture errors and use || true to avoid failure.

/*
* Compute pairwise SNP distances from core SNP alignment
* Input   : comparison group identifier + output directory + core SNP alignment FASTA
* Output  : pairwise SNP distance matrix
* Purpose : calculate pairwise distances between strains within the same Comparison group
*/
process SNP_COVERAGE_CORE {
    label 'maxforks_mid', 'mem_low', 'python'

    publishDir "${params.result}/1_SNPs-Intragroup/${comparison}", mode: "copy",
        pattern: "core_coverage.*"
    publishDir "${params.result}/dev/Summary/${comparison}", mode: "copy",
        pattern: "core_coverage.txt"

    input:
        tuple val(comparison),
            path(reference),
            path(core_ali),
            path(core_tab)

    output:
        tuple val(comparison),
            path("core_coverage.txt"),
            emit: coverage
        tuple val(comparison),
            path("core_coverage.*"),
            emit: files

    script:
    """
    touch core_coverage.txt

    if [[ ! -s "${core_ali}" || ! -s "${core_tab}" ]]; then
        echo -e "The core genome coverage could not be calculated." > core_coverage.log
    else
        strain_comparison_core_coverage.py \
            --alignment "${core_ali}" \
            --core "${core_tab}" \
            --output core_coverage.txt
    fi
    """
}

/*
* Compute pairwise SNP distances from core SNP alignment
* Input   : comparison group identifier + output directory + core SNP alignment FASTA
* Output  : pairwise SNP distance matrix
* Purpose : calculate pairwise distances between strains within the same Comparison group
*/
process SNP_DIST_CORE {
    label 'maxforks_mid', 'mem_low', 'cpus_mid', 'snippy'

    publishDir "${params.result}/1_SNPs-Intragroup/${comparison}", mode: "copy",
        pattern: "distances-w-recomb*"
    publishDir "${params.result}/dev/Summary/${comparison}", mode: "copy",
        pattern: "distances-w-recomb.tsv"

    input:
        tuple val(comparison),
            val(reference),
            path(core)

    output:
        tuple val(comparison),
            val(reference),
            path(core),
            path("distances-w-recomb.tsv"),
            emit: dist
        tuple val(comparison),
            path("distances-w-recomb.*"),
            emit: files

    script:
    """
    touch distances-w-recomb.tsv

    if [ ! -s "${core}" ]; then
        echo -e "The distances could not be calculated." > distances-w-recomb.log
    else
        afa-pairwise.pl ${core} > distances-w-recomb.tsv
    fi
    """
}

/*
* Compute SNP distance statistics from core and SNP alignment
* Input   : comparison group identifier + core SNP alignment + distance matrices
* Output  : SNP distance statistics files for core
* Purpose : calculate pairwise SNP distance statistics between strains
*/
process SNP_DIST_STATS {
    label 'maxforks_high', 'cpus_low', 'python'

    publishDir "${params.result}/1_SNPs-Intragroup/${comparison}", mode: "copy",
        pattern: "distances-w-recomb*"
    publishDir "${params.result}/dev/Summary/${comparison}", mode: "copy",
        pattern: "distances-w-recomb.stats.txt"

    input:
        tuple val(comparison),
            val(reference),
            path(core),
            path(core_distance)

    output:
        tuple val(comparison),
            path("distances-w-recomb.*"),
            emit: files
        val("SNIPPY_DONE"), emit: done

    script:
    """
    if [ ! -s "${core}" ]; then
        echo -e "The distances could not be calculated." > distances-w-recomb.log
    else
        strain_comparison_pairwise_stats.py \
            -i ${core_distance} \
            -o distances-w-recomb.stats.txt \
            -a ${core} \
            -r ${reference}
    fi
    """
}

/*
* Anonymise Snippy-core comparison results
* Input   : Snippy-core output directory
* Output  : anonymised Snippy-core files and comparison results
* Purpose : anonymise all occurrences of the original identifiers
*/
process ANONYMISED_SNIPPY_CORE {
    label 'maxforks_high', 'cpus_low', 'python'

    publishDir "${params.result}/1_SNPs-Intragroup/${comparison}", mode: "copy", 
        overwrite: true
    publishDir "${params.result}/dev/Summary/${comparison}", mode: "copy", 
        overwrite: true

    input:
        tuple val(comparison),
            path(list_files)
        path(metadata_anonymised)

    output:
        tuple val(comparison),
            path(list_files),
            emit: files
        val("SNIPPY-ANO_DONE"), emit: done

    script:

    def files_args = list_files.collect {
        "\"${it}\""
    }.join(' ')

    """
    tail -n +2 "${metadata_anonymised}" |
    awk -F '\\t' 'NF >= 2 && \$1 != "" && \$2 != "" {
        print \$2 "\\t" \$1
    }' |
    while IFS=\$'\\t' read -r previous_id id; do
        for file in ${files_args}; do
            if grep -qF "\$previous_id" "\$file"; then
                sed -i "s/\$previous_id/\$id/g" "\$file"
            fi
        done
    done
    """
}

/*
* Write Snippy-core comparison warnings
* Input   : list of skipped comparisons and associated warning messages
* Output  : Snippy comparison log file
* Purpose : generate a log file listing comparisons not processed by Snippy-core
*/
process SNIPPY_CORE_LOG {
    label 'maxforks_high', 'cpus_low', 'python'

    publishDir "${params.result}/LOGS", mode: "copy"

    input:
        path(log_entries)

    output:
        path("1_Snippy_${params.suffix}.log")

    script:
    """
    echo -e "Comparison\tINFO" > "1_Snippy_${params.suffix}.log"
    cat ${log_entries} >> "1_Snippy_${params.suffix}.log"
    """
}


// -----------------------------------------------------------------------------
/*
* Anonymise sample IDs in a ChewBBACA cgMLST matrix for GrapeTree
* Input   : cgMLST gene list, sample count, previous cgMLST matrix and NCBI data
* Output  : anonymised cgMLST matrix and TSV log mapping anonymised IDs to previous IDs
* Purpose : replace 12-digit sample IDs while preserving original IDs in a mapping log
*/
process ANONYMISED_GRAPETREE_TSV {
    label 'maxforks_high', 'cpus_low', 'python'

    publishDir "${params.result}/LOGS", mode: "copy",
        pattern: "2_${nb}genes_ID-Anonymised.log"
    publishDir "${params.result}/dev/2_cgMLST", mode: "copy",
        pattern: "cgMLST-${nb}genes_ID-Anonymised.tsv"

    input:
        tuple path(genes_list), 
            val(nb),
            path(previous)
    
    output:
        tuple path(genes_list), 
            val(nb),
            path("cgMLST-${nb}genes_ID-Anonymised.tsv"),
            emit: cgmlst
        path("2_${nb}genes_ID-Anonymised.log"), emit: log

    script:
    """
    strain_comparison_anonymise_tsv.py \
        --cgmlst ${previous} \
        --output "cgMLST-${nb}genes_ID-Anonymised.tsv" \
        --log "2_${nb}genes_ID-Anonymised.log"
    """
}

/*
* Prepare cgMLST alleles table
* Input   : samples metadata, cgMLST gene list and global chewBBACA summary table
* Output  : TSV containing Sample_ID and selected allele columns
* Purpose : extract the requested cgMLST scheme + log of missing samples
*/
process CGMLST_TSV_GRAPETREE {
    label 'maxforks_high', 'cpus_low', 'python'

    publishDir "${params.result}/dev/2_cgMLST/${comparison}/${nb}genes_GrapeTree", mode: "copy",
        pattern: "cgMLST-${nb}genes.tsv"

    input:
        tuple path(metadata),
            val(comparison),
            path(genes_list),
            val(nb),
            path(previous)

    output:
        tuple path(metadata),
            val(comparison),
            val(nb), 
            path("cgMLST-${nb}genes.tsv"), 
            emit: cgmlst_min
        tuple val("2_GrapeTree_${nb}genes_cgMLST"),
            path("2_GrapeTree_${nb}genes-${comparison}_cgMLST.log"),
            emit: log
        
    script:
    """
    strain_comparison_prepare_tsv.py \
        --cgmlst ${previous} \
        --metadata ${metadata} \
        --genes ${genes_list} \
        --comparison ${comparison} \
        --output "cgMLST-${nb}genes.tsv" \
        --only True \
        --log "2_GrapeTree_${nb}genes-${comparison}_cgMLST.log"
    """
}

/*
* Run GrapeTree minimum spanning tree inference
* Input   : cgMLST allele table
* Output  : Newick minimum spanning tree
* Purpose : infer an MSTreeV2 tree from allele profiles
*/
process CGMLST_GRAPETREE {
    label 'maxforks_high', 'mem_low', 'grapetree'

    publishDir "${params.result}/2_Clustering-cgMLST/${comparison}", mode: 'copy',
        pattern: "cgMLST-${nb}genes_GrapeTree.nwk"
    publishDir "${params.result}/2_Clustering-cgMLST/${comparison}", mode: 'copy',
        pattern: "Metadata-${comparison}_${params.suffix}.tsv"

    input:
        tuple path(metadata), 
            val(comparison), 
            val(nb),
            path(cgmlst_tsv)

    output:
        tuple path("Metadata-${comparison}_${params.suffix}.tsv"),
            val(comparison),
            val(nb),
            path("cgMLST-${nb}genes_GrapeTree.nwk"),
            emit: tree
        tuple val("2_GrapeTree_${nb}genes"),
            path("2_GrapeTree_${nb}genes-${comparison}_run.log"),
            emit: log

    script:
    """
    awk -F'\t' -v comp="${comparison}" '
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                if (\$i == "Comparison")
                    comp_col = i
            }
            print
            next
        }
        \$comp_col == comp
    ' ${metadata} > "Metadata-${comparison}_${params.suffix}.tsv"

    touch "2_GrapeTree_${nb}genes-${comparison}_run.log"
    touch "cgMLST-${nb}genes_GrapeTree.nwk"

    n_profiles=\$(tail -n +2 ${cgmlst_tsv} | cut -f2- | sort -u | wc -l)
    if [ "\$(wc -l < "${cgmlst_tsv}")" -le 1 ]; then
        echo -e "ALL\t${comparison}\tNO ALLELIC PROFILE" > "2_GrapeTree_${nb}genes-${comparison}_run.log"
        exit 0
    elif [ "\$n_profiles" -lt 2 ]; then
        echo -e "ALL\t${comparison}\tONLY ONE ALLELIC PROFILE" > "2_GrapeTree_${nb}genes-${comparison}_run.log"
        exit 0
    fi

    grapetree \
        -p ${cgmlst_tsv} \
        -m ${params.grape_model} \
        > "cgMLST-${nb}genes_GrapeTree.nwk"
    """
}

/*
* Anonymise sample IDs in a ChewBBACA cgMLST matrix for ReporTree
* Input   : cgMLST gene list, sample count, previous cgMLST matrix and NCBI data
* Output  : anonymised cgMLST matrix and TSV log mapping anonymised IDs to previous IDs
* Purpose : replace 12-digit sample IDs while preserving original IDs in a mapping log
*/
process ANONYMISED_REPORTREE_TSV {
    label 'maxforks_high', 'cpus_low', 'python'

    publishDir "${params.result}/LOGS", mode: "copy",
        pattern: "${nb}genes_ID-Anonymised.log"
    publishDir "${params.result}/dev/2_cgMLST", mode: "copy",
        pattern: "cgMLST-${nb}genes_*.tsv"

    input:
        tuple path(genes_list), 
            val(nb),
            path(previous),
            path(ncbi),
            path(nomenclature),
            path(previous_metadata),
            path(ncbi_metadata)
    
    output:
        tuple path(genes_list), 
            val(nb),
            path("${nb}genes_ID-Anonymised.tsv"),
            path(ncbi),
            path("${nb}genes_partitions.tsv"),
            path("${nb}genes_metadata.tsv"),
            path(ncbi_metadata),
            emit: cgmlst
        path("${nb}genes_ID-Anonymised.log"), emit: log

    script:
    """
    strain_comparison_anonymise_tsv.py \
        --cgmlst ${previous} \
        --nomenclature ${nomenclature} \
        --metadata ${previous_metadata} \
        --output "${nb}genes_ID-Anonymised.tsv" \
        --output-nom "${nb}genes_partitions.tsv" \
        --output-meta "${nb}genes_metadata.tsv" \
        --log "${nb}genes_ID-Anonymised.log"
    """
}

/*
* Prepare cgMLST alleles table
* Input   : samples metadata, cgMLST gene list and global chewBBACA summary table
* Output  : TSV containing Sample_ID and selected allele columns
* Purpose : extract the requested cgMLST scheme + log of missing samples
*/
process CGMLST_TSV_REPORTREE {
    label 'maxforks_high', 'python'

    publishDir "${params.result}/dev/2_cgMLST/${comparison}/${nb}genes_ReporTree", mode: "copy",
        pattern: "cgMLST-${nb}genes.tsv"

    input:
        tuple path(metadata),
            path(ncbi_metadata),
            val(comparison),
            path(genes_list),
            val(nb),
            path(previous),
            path(ncbi),
            path(nomenclature)

    output:
        tuple path(metadata),
            path(ncbi_metadata),
            val(comparison),
            path(genes_list),
            val(nb),
            path("cgMLST-${nb}genes.tsv"),
            path(nomenclature),
            emit: cgmlst_exp
        tuple val("2_ReporTree_${nb}genes_cgMLST"),
            path("2_ReporTree_${nb}genes-${comparison}_cgMLST.log"),
            emit: log
        
    script:
    """
    strain_comparison_prepare_tsv.py \
        --cgmlst ${previous} \
        --metadata ${metadata} \
        --other ${ncbi} \
        --genes ${genes_list} \
        --comparison ${comparison} \
        --output "cgMLST-${nb}genes.tsv" \
        --only False \
        --log "2_ReporTree_${nb}genes-${comparison}_cgMLST.log"
    """
}

/*
* Merge previous, NCBI and new metadata
* Input   : Previous metadata + NCBI metadata + new metadata
* Output  : Merged TSV metadata
* Purpose : Merge metadata by ID, resolve duplicates using priority and ensure unique IDs
*/
process MERGE_METADATA {
    label 'maxforks_high', 'python'

    publishDir "${params.result}/dev/2_cgMLST/${comparison}/${nb}genes_ReporTree", mode: 'copy',
        pattern: "Merged_metadata.tsv"

    input:
        tuple path(previous_metadata),
            path(ncbi_metadata),
            val(comparison),
            path(genes_list),
            val(nb),
            path(cgmlst_tsv),
            path(nomenclature),
            path(user_metadata)

    output:
        tuple path("Merged_metadata.tsv"),
            val(comparison),
            path(genes_list),
            val(nb),
            path(cgmlst_tsv),
            path(nomenclature),
            path(user_metadata)

    script:
    """
    strain_comparison_merge_metadata.py \
        --old-meta "${previous_metadata}" \
        --ncbi-meta "${ncbi_metadata}" \
        --new-meta "${user_metadata}" \
        --out-meta "Merged_metadata.tsv"
    """
}

/*
* Generate ReporTree visualisation
* Input   : nb genes + cgMLST allele tsv + metadata tsv
* Output  : ReporTree outputs
* Purpose : MLST newick tree and strain clustering
*/
process CGMLST_REPORTREE {
    label 'maxforks_low', 'mem_high', 'cpus_high', 'reportree'

    publishDir "${params.result}/2_Clustering-cgMLST/${comparison}/${nb}genes_ReporTree", mode: 'copy',
        pattern: "Lp${nb}genes*"

    input:
        tuple path(metadata),
            val(comparison),
            path(genes_list),
            val(nb),
            path(cgmlst_tsv),
            path(nomenclature),
            path(user_metadata)

    output:
        path("Lp${nb}genes*")
        tuple val("2_ReporTree_${nb}genes_run"),
            path("2_ReporTree_${nb}genes-${comparison}_run.log"),
            emit: log

    script:
    """
    touch "2_ReporTree_${nb}genes-${comparison}_run.log"

    n_profiles=\$(tail -n +2 ${cgmlst_tsv} | cut -f2- | sort -u | wc -l)
    if [ "\$(wc -l < "${cgmlst_tsv}")" -le 1 ]; then
        echo -e "${comparison}\tNO ALLELIC PROFILE\tNA" > "2_ReporTree_${nb}genes-${comparison}_run.log"
        exit 0
    elif [ "\$n_profiles" -lt 2 ]; then
        echo -e "${comparison}\tONLY ONE ALLELIC PROFILE\tNA" > "2_ReporTree_${nb}genes-${comparison}_run.log"
        exit 0
    fi

    zoom_opts=""
    case "${params.rep_zoom}" in
        analyse)
            samples_of_comparison=\$(awk -F'\t' -v comp="${comparison}" '
                NR==1 {
                    for (i=1; i<=NF; i++) {
                        if (\$i=="Comparison")
                            comp_col=i
                    }
                    next
                }
                \$comp_col==comp {
                    print \$1
                }
            ' ${user_metadata} | paste -sd "," -)
            zoom_opts="--unzip --sample_of_interest \${samples_of_comparison} --zoom-cluster-of-interest ${params.rep_interest} --site-inclusion ${params.rep_site_inclusion}"
            ;;
        none)
            zoom_opts=""
            ;;
        *)
            zoom_opts="--unzip --sample_of_interest ${params.rep_zoom} --zoom-cluster-of-interest ${params.rep_interest} --site-inclusion ${params.rep_site_inclusion}"
            ;;
    esac

    nomenclature_opts=""
    if [ -f "${nomenclature}" ]; then
        nomenclature_opts="--nomenclature-file ${nomenclature}"
    fi

    threshold_opts=""
    if [ ${params.rep_min_allele} != "none" ]; then
        if [ ${params.rep_max_allele} != "none" ]; then
            threshold_opts="--threshold ${params.rep_min_allele}-${params.rep_max_allele}"
        else
            threshold_opts="--threshold ${params.rep_min_allele}"
        fi
    fi

    reportree.py \
        --n_proc ${task.cpus} \
        -m ${metadata} \
        -a ${cgmlst_tsv} \
        -out Lp${nb}genes \
        -l ${genes_list} \
        --loci-called ${params.rep_loci_called} \
        --analysis ${params.rep_analysis} \
        --method ${params.rep_model} \
        --columns_summary_report ${params.rep_col_report} \
        --partitions2report 'all' \
        --metadata2report ${params.rep_col_metadata} \
        \$nomenclature_opts \
        \$zoom_opts \
        \$threshold_opts
    """
}

/*
* Write cgMLST allele matrix preparation warnings
* Input   : grouped log entries containing missing sample IDs and associated comparisons
* Output  : cgMLST preparation log file, grouped by schema
* Purpose : generate a log file listing samples missing from previous cgMLST allele matrices
*/
process CGMLST_LOG {
    label 'maxforks_high', 'cpus_low', 'python'

    publishDir "${params.result}/LOGS", mode: "copy"

    input:
        tuple val(schema_name),
            path(log_entries)

    output:
        path("${schema_name}.log")
        val("CGMLST_DONE"), emit: done

    script:
    """
    echo -e "ID\tComparison\tINFO" > "${schema_name}.log"
    cat ${log_entries} >> "${schema_name}.log"
    """
}


// -----------------------------------------------------------------------------
/*
* Generate HTML report for each comparison
* Input   : signal that all processes are done
* Output  : one HTML report per comparison
* Purpose : summarize data availability, SNP analyses, cgMLST results and phylogenetic analyses
*/
process GENERATE_COMPARISON_REPORT {
    label 'maxforks_high', 'cpus_low', 'python'
    publishDir "${params.result}", mode: "copy"

    input:
        val(all_done)
        path(software_tsv)

    output:
        path("SUMMARY_REPORTS/Summary_*.html")

    script:
    """
    strain_comparison_summary_html.py \
        --input-dir ${params.result}/dev/Summary \
        --software ${software_tsv} \
        --output-dir SUMMARY_REPORTS
    """
}


// -----------------------------------------------------------------------------
/*
* Information about Software used for analysis
* Input   : all params.values
* Output  : software version (txt)
* Purpose : save the information about software version
*/
process CREATE_INFO {
    input:
        val(pipeline_version)
        val(suffix)
        val(input_dir)
        val(metadata)
        val(result)

        val(adapters)
        val(anonymous)
        val(intra_snippy)
        val(clustering)

        val(path_fasta)
        val(fasta_prefix)
        val(fasta_suffix)
        val(fasta_ext)

        val(path_fastq)
        val(fastq_prefix)
        val(fastq_suffix)
        val(fastq_ext)

        val(min_quality)
        val(min_length)

        val(snippy_opts)

        val(chewbbaca_set)

        val(grape_model)

        val(rep_interest)
        val(rep_site_inclusion)
        val(rep_min_allele)
        val(rep_max_allele)
        val(rep_loci_called)
        val(rep_col_metadata)
        val(rep_col_report)
        val(rep_model)
        val(rep_analysis)
        val(rep_zoom)

    output:
        path("pipeline_${suffix}.txt")

    script:
    def shellQuote = { value ->
        "'" + value.toString().replace("'", "'\\''") + "'"
    }

    def args = [
        pipeline_version, suffix, input_dir, metadata, result,
        adapters, anonymous, intra_snippy, clustering,
        path_fasta, fasta_prefix, fasta_suffix, fasta_ext,
        path_fastq, fastq_prefix, fastq_suffix, fastq_ext,
        min_quality, min_length,
        snippy_opts,
        chewbbaca_set, grape_model,
        rep_interest, rep_site_inclusion, rep_min_allele, rep_max_allele,
        rep_loci_called, rep_col_metadata, rep_col_report,
        rep_model, rep_analysis, rep_zoom
    ]

    def quotedArgs = args.collect { shellQuote(it) }.join(' \\\n        ')

    """
    strain_comparison_create_info.sh \
        ${quotedArgs}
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

process SNIPPY_INFO {
    label 'snippy'

    input:
        path(file) 

    output: 
        path("snippy_${params.suffix}.txt")

    script:
    """
    software_track_file="snippy_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "SNIPPY VERSION" >> \$software_track_file
    snippy --version >> \$software_track_file
    """
}

process GRAPETREE_INFO {
    label 'grapetree'

    input:
        path(file) 

    output: 
        path("grapetree_${params.suffix}.txt")

    script:
    """
    software_track_file="grapetree_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "GRAPETREE VERSION" >> \$software_track_file
    echo ${task.ext.version} >> \$software_track_file || true
    """
}

process REPORTREE_INFO {
    label 'reportree'

    input:
        path(file) 

    output: 
        path("reportree_${params.suffix}.txt")

    script:
    """
    software_track_file="reportree_${params.suffix}.txt"
    cat $file > \$software_track_file

    echo "" >> \$software_track_file

    echo "REPORTREE VERSION" >> \$software_track_file
    reportree.py --version >> \$software_track_file || true
    """
}

process PUBLISH_INFO {
    label 'fastqc'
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
