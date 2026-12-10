# Changelog

All notable changes to the pipeline will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

---

## [Unreleased]

---

## [v1.0.1] - 2026-12-10

### Added 

- Version of the pipeline in config file + CREATE_INFO()
- Added automatic email notifications
    - at pipeline start and completion to inform users of the analysis status.
    - failure notification email including Nextflow exit status, execution information, log file path, and the last 100 lines of Nextflow output for troubleshooting.

### Changed

- ReadMe updated

---

## [v1.0.0] - 2026-12-09

### Added

- Identification of organisms present in the samples using Kraken2.
- Addition of labels for memory and CPU resources.
- Creation of a file listing the samples analysed and their status (undetermined or positive for Legionella).
- Option to choose whether the data should be denoised using DADA2 or deduplicated using Vsearch.
- Checking that FastQ files are not empty at the start.

### Changed

- Adaptation of the pipeline for execution across multiple machines and users.
    - Adjustment of DB path.
    - Change permissions for folders created by the launch script.
- Improvements to the management and publication of output.
    - Directory structure.

### Fixed

- Fixed SLURM execution issues relating to time limits and return codes.
- Fixed issues relating to TMP_DIR and WORK_DIR during execution via SLURM.
- Fixed issue relating to the creation of the TMP_DIR directory when launching via bash.

---

## [Beta] - 2026-05-06

### Added 

- Set-up of the amplicon analysis pipeline using QIIME 2.
- Automation of the main stages of amplicon data processing.
- Management of sequence files and metadata.
- Generation of the QIIME 2 results required for downstream analyses.
- Organisation of artefacts and results within a dedicated directory structure.
