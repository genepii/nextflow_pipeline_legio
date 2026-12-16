#!/usr/bin/env nextflow
    
// enable dsl2
nextflow.enable.dsl=2


// -----------------------------------------------------------------------------
// MAIN WORFLOW FOR COMPARISON OF STRAINS
// -----------------------------------------------------------------------------


// -----------------------------------------------------------------------------
// INCLUDE MODULES
// -----------------------------------------------------------------------------

include {
    FIND_FASTA
    FIND_FASTQ
    BUILD_METADATA
    ANONYMISED_METADATA
    CHECK_METADATA
    TRIM_FASTP
    SNP_SNIPPY
    NB_VARIANT_SNIPPY
    SNP_SNIPPY_CORE
    ANONYMISED_SNIPPY_CORE
    SNP_COVERAGE_CORE
    SNP_DIST_CORE
    SNP_DIST_STATS
    SNIPPY_CORE_LOG
    ANONYMISED_GRAPETREE_TSV
    CGMLST_TSV_GRAPETREE
    CGMLST_GRAPETREE
    MERGE_METADATA
    ANONYMISED_REPORTREE_TSV
    CGMLST_TSV_REPORTREE
    CGMLST_REPORTREE
    CGMLST_LOG
    CREATE_INFO
    FASTP_INFO
    PYTHON_INFO
    SNIPPY_INFO
    GRAPETREE_INFO
    REPORTREE_INFO
    PUBLISH_INFO
    GENERATE_COMPARISON_REPORT
} from "./modules/modules_strain_comparison.nf"


// -----------------------------------------------------------------------------
// WORKFLOW
// -----------------------------------------------------------------------------

workflow {

    // ---------------------------
    // TRACKING CONFIG
    // ---------------------------
    // NB : We could use a config.json file to avoid this lengthy call, 
    // but it was decided to stick with a standard Nextflow config.txt file 
    CREATE_INFO(
        params.pipeline_version,
        params.suffix,
        params.input,
        params.metadata,
        params.result,
        params.adapters,
        params.anonymous,
        params.intra_snippy,
        params.clustering,
        groovy.json.JsonOutput.toJson(params.path_fasta),
        groovy.json.JsonOutput.toJson(params.fasta_prefix),
        groovy.json.JsonOutput.toJson(params.fasta_suffix),
        groovy.json.JsonOutput.toJson(params.fasta_ext),
        groovy.json.JsonOutput.toJson(params.path_fastq),
        groovy.json.JsonOutput.toJson(params.fastq_prefix),
        groovy.json.JsonOutput.toJson(params.fastq_suffix),
        groovy.json.JsonOutput.toJson(params.fastq_ext),
        params.min_quality,
        params.min_length,
        params.snippy_opts,
        groovy.json.JsonOutput.toJson(params.chewbbaca_set),
        params.grape_model,
        params.rep_interest,
        params.rep_site_inclusion,
        params.rep_min_allele,
        params.rep_max_allele,
        params.rep_loci_called,
        params.rep_col_metadata,
        params.rep_col_report,
        params.rep_model,
        params.rep_analysis,
        params.rep_zoom
    )
    FASTP_INFO(CREATE_INFO.out)
    PYTHON_INFO(FASTP_INFO.out)
    SNIPPY_INFO(PYTHON_INFO.out)
    GRAPETREE_INFO(SNIPPY_INFO.out)
    REPORTREE_INFO(GRAPETREE_INFO.out)
    PUBLISH_INFO(REPORTREE_INFO.out)


    // HTML Summary execution signal
    ch_done = channel.empty()

    // ---------------------------
    // METADATA FILE SCREENING
    // ---------------------------
    FIND_FASTA(params.metadata)
    FIND_FASTQ(params.metadata)

    // Metadata with tmp path (out.metadata) and real path (out.tracking)
    BUILD_METADATA(FIND_FASTA.out.tmppath, 
        FIND_FASTQ.out.tmppath, 
        FIND_FASTA.out.realpath, 
        FIND_FASTQ.out.realpath
        )
    metadata_built = BUILD_METADATA.out.metadata
    metadata_tracking = BUILD_METADATA.out.tracking

    if (params.anonymous) {
        ANONYMISED_METADATA(metadata_built, BUILD_METADATA.out.tracking)
        metadata_built = ANONYMISED_METADATA.out.metadata
        metadata_tracking = ANONYMISED_METADATA.out.tracking
    }

    // LOG for samples not found
    CHECK_METADATA(metadata_built)
    metadata_nopath=CHECK_METADATA.out.metadata


    if (params.intra_snippy) {
        
        // ---------------------------
        // TRIMMING
        // ---------------------------
        fastq_for_trim_ch = CHECK_METADATA.out.fastq
            .splitCsv(
                header: true,
                sep: "\t"
            )
            .map { row ->
                tuple(
                    row.ID,
                    row.Comparison,
                    file(row.READS_1),
                    file(row.READS_2)
                )
            }
            .unique()
            
        if (params.intra_snippy) {
            TRIM_FASTP(fastq_for_trim_ch)
        }

        // ---------------------------
        // CORE + SNP - 1st fasta vs fastq
        // ---------------------------

        // Get the 1st fasta found for each comparison value
        ref_by_comparison_ch = CHECK_METADATA.out.fasta
            .splitCsv(
                header: true,
                sep: "\t"
            )
            .map { row ->
                tuple(
                    row.Comparison,
                    file(row.FASTA)
                )
            }
            .groupTuple()
            .map { comparison, fasta_list ->
                tuple(
                    fasta_list[0],
                    comparison
                )
            }

        // 1 sample from given comparison + reference (To search for SNPs)
        sample_ref_ch = TRIM_FASTP.out
            .combine(ref_by_comparison_ch, by: 1)
            .unique()
            .map { comparison, sample_id, r1, r2, reference ->
                tuple(
                    sample_id,
                    comparison,
                    reference,
                    r1,
                    r2
                )
            }
        SNP_SNIPPY(sample_ref_ch)

        // All SNPs results from given comparison + reference (To search for core SNPs)
        all_snps_ch = SNP_SNIPPY.out.dir
            .map { sample_id, comparison, reference, snippy_dir ->
                tuple(
                    comparison,
                    reference,
                    snippy_dir
                )
            }
            .groupTuple()
            .map { comparison, reference_list, snippy_dir_list ->
                tuple(
                    comparison,
                    reference_list[0],
                    snippy_dir_list.findAll {
                        it.parent.fileName.toString() == comparison
                    }.unique()
                )
            }

        // Create a LOG if no Variant detected or only 1 sample
        NB_VARIANT_SNIPPY(all_snps_ch)

        SNP_SNIPPY_CORE(all_snps_ch)

        snp_logs_ch = NB_VARIANT_SNIPPY.out.log
            .mix(SNP_SNIPPY_CORE.out.log)
            .collect()
        SNIPPY_CORE_LOG(snp_logs_ch)

        SNP_COVERAGE_CORE(SNP_SNIPPY_CORE.out.coverage)

        SNP_DIST_CORE(SNP_SNIPPY_CORE.out.core_ali)
        SNP_DIST_STATS(SNP_DIST_CORE.out.dist)
        
        ch_done = ch_done.mix(SNP_DIST_STATS.out.done)

        if (params.anonymous) {

            snippy_anonymised_ch = NB_VARIANT_SNIPPY.out.files
                .map { comparison, file ->
                    tuple(comparison, file)
                }

            snippy_anonymised_ch = snippy_anonymised_ch.mix(

                SNP_SNIPPY_CORE.out.files
                    .flatMap { comparison, files ->
                        (files instanceof Collection ? files : [files])
                            .collect { file -> tuple(comparison, file) }
                    },

                SNP_COVERAGE_CORE.out.files
                    .flatMap { comparison, files ->
                        (files instanceof Collection ? files : [files])
                            .collect { file -> tuple(comparison, file) }
                    },

                SNP_DIST_CORE.out.files
                    .flatMap { comparison, files ->
                        (files instanceof Collection ? files : [files])
                            .collect { file -> tuple(comparison, file) }
                    },

                SNP_DIST_STATS.out.files
                    .flatMap { comparison, files ->
                        (files instanceof Collection ? files : [files])
                            .collect { file -> tuple(comparison, file) }
                    }
            )

            snippy_anonymised_ch = snippy_anonymised_ch
                .groupTuple()
                .map { comparison, files ->
                    def unique_files = files.unique { it.name }
                    tuple(comparison, unique_files)
                }

            ANONYMISED_SNIPPY_CORE(
                snippy_anonymised_ch,
                metadata_tracking
            )

            ch_done = ch_done.mix(ANONYMISED_SNIPPY_CORE.out.done)
        }

        all_done = ch_done.collect()
        GENERATE_COMPARISON_REPORT(all_done, PUBLISH_INFO.out)

    }


    if (params.clustering) {
        // Extract unique comparison values
        comparisons_ch = metadata_nopath
            .splitCsv(
                header: true,
                sep: '\t'
            )
            .map { row ->
                row.Comparison
            }
            .unique()

        // ---------------------------
        // CGMLST - GrapeTree
        // ---------------------------
        // Create cgMLST schemes enabled for GrapeTree
        grapetree_schema_ch = Channel
            .from(params.chewbbaca_set)
            .filter { scheme ->
                scheme.grapetree
            }
            .map { scheme ->
                tuple(
                    file(scheme.genes),
                    scheme.nb,
                    file(scheme.previous)
                )
            }
        
        if (params.anonymous) {
            ANONYMISED_GRAPETREE_TSV(grapetree_schema_ch)
            grapetree_schema_ch = ANONYMISED_GRAPETREE_TSV.out.cgmlst
        }
        
        // Create input tuples for TSV preparation
        // Use the user metadata, not the previous one (config)
        grapetree_prepare_ch = comparisons_ch
            .combine(metadata_nopath)
            .combine(grapetree_schema_ch)
            .map { comparison, metadata, genes, nb, previous ->
                tuple(
                    metadata,
                    comparison,
                    genes,
                    nb,
                    previous
                )
            }
        
        // For each comparison : not optimised, but in case of future changes
        CGMLST_TSV_GRAPETREE(grapetree_prepare_ch)

        CGMLST_GRAPETREE(CGMLST_TSV_GRAPETREE.out.cgmlst_min)


        // ---------------------------
        // CGMLST - ReporTree
        // ---------------------------    
        // Create cgMLST schemes enabled for ReporTree
        reportree_schema_ch = Channel
            .from(params.chewbbaca_set)
            .filter { scheme ->
                scheme.reportree
            }
            .map { scheme ->
                tuple(
                    file(scheme.genes),
                    scheme.nb,
                    file(scheme.previous),
                    file(scheme.ncbi),
                    file(scheme.nomenclature),
                    file(scheme.previous_metadata),
                    file(scheme.ncbi_metadata)
                )
            }

        if (params.anonymous) {
            ANONYMISED_REPORTREE_TSV(reportree_schema_ch)
            reportree_schema_ch = ANONYMISED_REPORTREE_TSV.out.cgmlst
        }
        
        // Create input tuples for TSV preparation
        reportree_prepare_ch = comparisons_ch
            .combine(reportree_schema_ch)
            .map { comparison, genes, nb, previous, ncbi, nomenclature, previous_metadata, ncbi_metadata ->
                tuple(
                    previous_metadata,
                    ncbi_metadata,
                    comparison,
                    genes,
                    nb,
                    previous,
                    ncbi,
                    nomenclature
                )
            }

        CGMLST_TSV_REPORTREE(reportree_prepare_ch)

        // Create input tuples for GrapeTree
        reportree_merged_ch = CGMLST_TSV_REPORTREE.out.cgmlst_exp
            .combine(metadata_nopath)

        MERGE_METADATA(reportree_merged_ch)

        CGMLST_REPORTREE(MERGE_METADATA.out)


        // ---------------------------
        // CGMLST - Logs
        // ---------------------------
        cgmlst_log_ch = CGMLST_TSV_GRAPETREE.out.log
            .mix(CGMLST_GRAPETREE.out.log)
            .mix(CGMLST_TSV_REPORTREE.out.log)
            .mix(CGMLST_REPORTREE.out.log)
            .groupTuple(by: 0)
        CGMLST_LOG(cgmlst_log_ch)

        ch_done = ch_done.mix(CGMLST_LOG.out.done)
    }
}
