# Changelog

All notable changes to the pipeline will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

---

## [1.0.2] - 2026-12-

### Added

- Add decompression of ReporTree zoom outputs using --unzip.

### Changed

- Extraction of comparison-specific samples for GrapeTree:
    - Retain the header and metadata samples matching the exact Comparison value.
    - Retain the header and cgMLST samples matching the exact Comparison value.

### Fixed

- Commentary issues.
- Support samples shared across multiple comparisons.

---

## [Beta] - 2026-12-10 (1.0.1)

### Added 

- Generation of an HTML report for each comparison.
    - Addition of a table of contents to the HTML report.
    - Addition of sections dedicated to:
        - Data analysed
        - Detection of SNPs
            - core tab
            - distances
            - summary variants
            - core coverage of genome 
    - Improved presentation of HTML headings and anchors.
    - Search feature in table.
- Addition of labels for memory and CPU resources.
- Options added to the pipeline:
    - Option to anonymise sample names in the output. 
    - Selection of analyses to run: intragroup SNPs and/or cgMLST analysis.
    - Possibility to merge NCBI/external database strain results with local ones for cgMLST.
- Version of the pipeline in config file + CREATE_INFO()
- Added automatic email notifications
    - at pipeline start and completion to inform users of the analysis status.
    - failure notification email including Nextflow exit status, execution information, log file path, and the last 100 lines of Nextflow output for troubleshooting.

### Changed

- Adaptation of the pipeline for execution across multiple machines and users.
    - Adjustment of DB path.
    - Change permissions for folders created by the launch script.
- Creation of an indicator for alleles that are absent in some samples but not in all during the retrieval of cgMLST profiles.

### Fixed

- Fixed SLURM execution issues relating to time limits and return codes.
- Fixed issues relating to TMP_DIR and WORK_DIR during execution via SLURM.
- Fixed issue relating to the creation of the TMP_DIR directory when launching via bash.
- Commentary issues.

### Known issues

- ReporTree issue if IDs consist solely of numeric characters and the leading zeros are omitted.
    - Awaiting a fix from the developers; issue raised on GitHub.

---

## [Alpha] - 2026-08-12

### Added 

- Implementation of a strain comparison pipeline.
- Addition of a process to search for FASTA assemblies / FASTQ files associated with samples.
    - Recursive search for available assemblies/reads.
    - Selection of the most recent assembly/reads where multiple versions exist.
- Enrichment of the metadata table with the path to the FASTA assembly / FASTQ files.
