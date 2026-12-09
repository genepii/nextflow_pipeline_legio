# Configuration file

This configuration file defines:

- the execution environment (Singularity, local profile, resources),
- the computational resources allocated to each pipeline process,
- the default analysis parameters,
- the locations of input, output and reference files.

---

> [!IMPORTANT]
> Some parameter values shown in this configuration file are **default values only** and are **overridden by the corresponding `start_*.sh` launcher script**.
>
> These parameters should preferably be modified through the launcher script (or its command-line options when available), as the launcher defines the values actually used during pipeline execution.
>
> In the configuration file, this section begins with:
>
> ```groovy
> // -----------------------------------------------------------------------------
> // Notes : Settings below are set by the `start_XXX.sh` script;
> //     values shown are indicative only and apply if the script is run directly.
> // -----------------------------------------------------------------------------
> ```
>
> and ends with:
>
> ```groovy
> // -------------------------------------------------------------------------
> // Notes : Settings below are set by the `XXX.config` file.
> // -------------------------------------------------------------------------
> ```
>
> Parameters located between these two comment blocks are managed by the launcher script. All parameters below the second comment block are read directly from the configuration file.

---

# Execution environment

## Pipeline information

| Parameter | Description |
|-----------|-------------|
| `pipeline_version` | Version of the pipeline |

---

## User and temporary directory

| Parameter | Description |
|-----------|-------------|
| `user` | Current Linux username (`$USER`). If unavailable, defaults to `blast-user`. |
| `baseScratch` | Directory used for temporary files and as the container home directory. |
| `matplotlibConfig` | Directory used for Matplotlib’s configuration and cache files. |

---

## Singularity configuration

| Parameter | Description |
|-----------|-------------|
| `enabled` | Enables execution inside Singularity containers. |
| `autoMounts` | Automatically mounts host directories into the container. |
| `runOptions` | Additional options passed to Singularity at runtime. |

### `runOptions`

| Option | Description |
|--------|-------------|
| `--bind /srv/scratch/iai` | Makes the scratch filesystem available inside the container. |
| `--bind /srv/net/cluqumngs` | Makes the sequencing storage available inside the container. |
| `--env TMPDIR=${baseScratch}` | Uses the scratch directory for temporary files. |
| `--env HOME=${baseScratch}` | Sets the container home directory to the scratch directory. |

---

# Execution profile

The `local` profile runs the workflow directly on the local machine.

| Parameter | Value | Description |
|-----------|------:|-------------|
| `process.executor` | `local` | Local execution. |
| `executor.cpus` | `16` | Maximum number of CPUs available to the executor. |
| `executor.memory` | `300 GB` | Maximum amount of memory available to the executor. |

---

# Global process settings

| Parameter | Description |
|-----------|-------------|
| `cpus` | `1` | Default number of CPUs allocated to each process. |
| `maxForks` | `1` | Maximum number of tasks from the same process that can run simultaneously. |
| `memory` | `1GB` | Default amount of memory allocated to each process. |
| `errorStrategy` | `137` | Defines how Nextflow handles a process when an error occurs. |
| `maxRetries` | `2` | Maximum number of times a failed process can be retried. |
| `scratch = true` | Executes each process inside a temporary scratch directory. |
| `TMPDIR = baseScratch` | Sets the location for temporary files. |
| `MPLCONFIGDIR = matplotlibConfig` | Sets the location for Matplotlib’s configuration and cache files. |

---

# Process resources

Each process label defines the container image.
There are also labels to specify CPU usage, memory usage and the number of forks permitted. 

---

# Pipeline parameters

The following parameters define the analysis to be performed.

## General parameters

| Parameter | Description |
|-----------|-------------|
| `analyse_ID` | Analysis identifier automatically generated from the current date (STR). |
| `suffix` | Sequencing run identifier. Usually corresponds to the sequencing date (`YYYYMMDD`) (STR). |
| `input_dir` | Directory containing the input FASTQ files (PATH). |
| `result` | Output directory where all analysis results are written (PATH). |
| `paired_end` | Enables paired-end analysis (`true`) or single-end analysis (`false`) (true/false). |
| `adapters` | Enables adapter trimming using Fastp (true/false). |
| `decontamination` | Enables host-read removal using BBWrap (true/false). |
| `downsampling` | Enables read downsampling before downstream analyses (true/false). |
| `kraken2_assign` | Enables taxonomic classification using Kraken2 (true/false). |

---

# Downsampling

| Parameter | Description |
|-----------|-------------|
| `bbtools_downsampled` | Fraction of reads retained after downsampling, e.g. `0.5` keeps 50% of reads (FLOAT). |

---

# FASTP parameters

| Parameter | Description |
|-----------|-------------|
| `min_quality` | Minimum Phred quality score required to retain bases (INT). |
| `min_length` | Minimum read length after trimming (INT). |

---

# BBWrap decontamination

| Parameter | Description |
|-----------|-------------|
| `bbwrap_ref` | Reference FASTA file. If empty, the indexed database specified by `bbwrap_path` is used (PATH). |
| `bbwrap_path` | Path to the indexed BBMap reference database (PATH). |
| `bbwrap_min_id` | Minimum alignment identity (FLOAT). |
| `bbwrap_max_indel` | Maximum allowed indel length (INT). |
| `bbwrap_bwr` | Bandwidth ratio used during alignment (FLOAT). |
| `bbwrap_bw` | Alignment bandwidth (INT). |
| `bbwrap_min_hits` | Minimum number of matching seeds required (INT). |
| `bbwrap_qtrim` | Quality trimming mode (`r`, `l` or `rl`). |
| `bbwrap_trimq` | Quality threshold used for trimming (INT). |
| `bbwrap_qin` | Input FASTQ quality encoding, typically `33` (INT). |

---

# Kraken2

| Parameter | Description |
|-----------|-------------|
| `kraken2_db` | Path to the Kraken2 database (PATH). |
| `format_mpa` | Produces MetaPhlAn-compatible output format. If disabled, MPA-related processes should also be removed from the workflow (true/false). |

---

# Merged reads (FLASH)

| Parameter | Description |
|-----------|-------------|
| `min_overlap` | Minimum overlap length required to merge paired-end reads (INT). |
| `max_overlap` | Maximum overlap length allowed for merging (INT). |
| `dovetail_overlap` | Allows merging of reads with dovetail overlaps (true/false). |

---

# BLASTN amplicon classification

| Parameter | Description |
|-----------|-------------|
| `blast_db` | Path to the BLAST nucleotide database (PATH). |
| `perc_id` | Minimum sequence identity (%) required for a strict match (INT). |
| `loose_id` | Minimum sequence identity (%) required for a loose match (INT). |
| `query_cov` | Minimum query coverage (%) per HSP for a strict match (INT). |
| `loose_cov` | Minimum query coverage (%) per HSP for a loose match (INT). |
| `min_qlen` | Minimum query sequence length (bp) for a strict match (INT). |
| `loose_qlen` | Minimum query sequence length (bp) for a loose match (INT). |
| `delta_bitscore` | Maximum allowed bitscore difference between the best hit and alternative hits before reporting an ambiguous assignment (INT). |

---

# Working directory

| Parameter | Description |
|-----------|-------------|
| `workDir` | Nextflow working directory where intermediate files are stored. By default: `${params.result}/work` (PATH). |