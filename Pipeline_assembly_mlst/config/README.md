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
| `user` | Current Linux username (`$USER`). If unavailable, defaults to `assemblymlst-user`. |
| `baseScratch` | Directory used for temporary files and as the container home directory. |
| `matplotlibConfig` | Directory used for Matplotlib’s configuration and cache files. |

---

## Singularity configuration

| Parameter | Description |
|-----------|-------------|
| `enabled` | Enables execution inside Singularity containers. |
| `autoMounts` | Automatically mounts host directories into the container. |
| `runOptions` | Additional options passed to Singularity at runtime. |
| `envWhitelist` | Environment variables allowed to be inherited by the container. |

### `runOptions`

| Option | Description |
|--------|-------------|
| `--bind /srv/scratch/iai` | Makes the scratch filesystem available inside the container. |
| `--bind /srv/net/cluqumngs` | Makes the sequencing storage available inside the container. |
| `--bind ${baseScratch}:${baseScratch}` | Ensures the Nextflow temporary directory exists inside a filesystem accessible by the container. |
| `--cleanenv` | Starts the container with a clean environment, except explicitly defined variables. |
| `--no-home` | Prevents mounting the host user's home directory. |
| `--containall` | Provides stronger isolation of filesystem, PID and environment namespaces. |
| `--env TMPDIR=${baseScratch}` | Defines the temporary directory used by tools. |
| `--env NXF_TEMP=${baseScratch}` | Defines the Nextflow temporary directory. |
| `--env NXF_SCRATCH=${baseScratch}` | Defines the Nextflow scratch directory. |
| `--env HOME=${baseScratch}` | Sets the container home directory. |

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
| `momps` | Enables MOMP-S analysis (true/false). |
| `snpeff_other` | Enables annotation using an additional SnpEff database (true/false). |
| `rep_zoom` | ReporTree zoom mode: analyze all samples from metadata, all samples, no zoom, or selected sample IDs (`analyse`, `all`, `none`, or one/multiple sample IDs such as `SampleA` or `SampleA,SampleB`). |

---

# Prerequisites

| Parameter | Description |
|-----------|-------------|
| `min_raw_seq` | Minimum number of raw reads required to be considered acceptable for the analysis (INT). |

---

# Reformat / downsampling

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

# Kraken2 classification

| Parameter | Description |
|-----------|-------------|
| `kraken2_db` | Path to the Kraken2 database (PATH). |
| `format_mpa` | Produces MetaPhlAn-compatible output format. If disabled, MPA-related processes should also be removed from the workflow (true/false). |

---

# ElGato species identification

| Parameter | Description |
|-----------|-------------|
| `spp_target` | Kraken2 species name used as target organism (STR). |
| `min_ratio_target` | Minimum proportion of target species reads (FLOAT). |
| `min_ratio_legio` | Minimum proportion of reads assigned to the genus *Legionella* (FLOAT). |
| `min_ratio_legia` | Minimum proportion of reads assigned to the group *Legionellaceae* (FLOAT). |
| `elgato_depth` | Minimum sequencing depth required for allele calling (INT). |
| `elgato_kmers` | Kmer sized used for mapping by minimap2 in El Gato tool (INT). |

---

# Minimap2 antibiotic resistance mapping

| Parameter | Description |
|-----------|-------------|
| `minimap_ref` | Reference FASTA containing resistance genes (PATH). |
| `minimap_opt*` | Minimap2 alignment options controlling sensitivity, scoring, filtering and output behaviour (see [manual](https://lh3.github.io/minimap2/minimap2.html)). |

---

# FreeBayes variant calling

| Parameter | Description |
|-----------|-------------|
| `freeb_targets` | BED file containing targeted resistance regions (PATH). |
| `freeb_theta` | Expected heterozygosity parameter (FLOAT). |
| `freeb_ploidy` | Assumed ploidy level (INT). |
| `freeb_best_n` | Maximum number of alternate alleles reported (INT). |
| `freeb_haplo_len` | Minimum haplotype length (INT). |
| `freeb_max_it` | Maximum iterations (INT). |
| `freeb_max_dep` | Maximum coverage depth considered (INT). |
| `freeb_min_mapqual` | Minimum mapping quality (INT). |
| `freeb_min_basequal` | Minimum base quality (INT). |
| `freeb_min_var` | Minimum number of supporting reads for variants (INT). |
| `freeb_min_dep` | Minimum depth required for variant calling (INT). |

---

# BCFtools filtering

| Parameter | Description |
|-----------|-------------|
| `bcf_min_freq` | Minimum allele frequency (FLOAT). |
| `bcf_saf` | Minimum number of supporting forward reads (INT). |
| `bcf_sar` | Minimum number of supporting reverse reads (INT). |
| `bcf_qa` | Minimum alignment quality (INT). |

---

# SnpEff annotation

| Parameter | Description |
|-----------|-------------|
| `snpeff_amr_config` | SnpEff configuration file for antimicrobial resistance annotation (PATH). |
| `snpeff_amr_scheme` | Annotation database name for resistance genes (STR). |
| `snpeff_other_config` | Additional SnpEff configuration file (PATH). |
| `snpeff_other_scheme` | Additional annotation database name (STR). |

---

# Assembly parameters

| Parameter | Description |
|-----------|-------------|
| `min_length_contig` | Minimum contig length retained after assembly (INT). |

---

# FastFinder metadata

| Parameter | Description |
|-----------|-------------|
| `fastfinder_desc` | Metadata field names for FastFinder, comma-separated values (STR). |
| `fastfinder_value` | Expected values associated with the selected metadata fields, comma-separated values (STR). |

---

# FastANI

| Parameter | Description |
|-----------|-------------|
| `fastani_genomes` | Reference genome list used for ANI comparison (PATH). |
| `fastani_min` | Minimum ANI threshold (INT). |

---

# ReporTree

| Parameter | Description |
|-----------|-------------|
| `rep_metadata` | Metadata file used by ReporTree (PATH). |
| `rep_partition` | ReporTree partitions directory containing partition files named according to the `${strain}_${nb}genes_partitions.tsv` format, e.g. `Lp_4707genes_partitions.tsv` (PATH). |
| `rep_interest` | Cluster threshold used to define the group of samples included in the zoom analysis (INT). |
| `rep_site_inclusion` | Minimum proportion of sites required for the zoom analysis (FLOAT). |
| `rep_min_allele` | Minimum allele threshold for clustering (INT or `none` for all clusters / no threshold). |
| `rep_max_allele` | Maximum allele threshold for clustering (INT or `none` for one cluster at rep_min_allele). |
| `rep_loci_called` | Minimum proportion of called loci required (FLOAT). |
| `rep_col_metadata` | Metadata column used for grouping (STR). |
| `rep_col_report` | Metadata column to report during grouping (STR). |
| `rep_model` | Specifies the model used to construct the phylogenetic tree (STR). |
| `rep_analysis` | Specifies the software used to perform the phylogenetic analysis (STR). |

---

# chewBBACA and Grapetree

| Parameter | Description |
|-----------|-------------|
| `lb_set` | Configuration list for *Legionella longbeachae* cgMLST/wgMLST schemas. |
| `lp_set` | Configuration list for *Legionella pneumophila* cgMLST/wgMLST schemas. |
| `genes` | chewBBACA schema directory (PATH). |
| `ptf` | Protein translation file (PATH). |
| `lit` | Locus information table (PATH). |
| `nb` | Number of loci in the scheme (INT). |
| `grapetree` | Enables Grapetree analysis (true/false). |
| `reportree` | Enables ReporTree analysis (true/false). |

---

# Specific alleles

| Parameter | Description |
|-----------|-------------|
| `alleles_set` | List of specific alleles to extract and report. Allele identifiers must correspond to alleles available in the `{genes}` schema files. |
| `id` | Allele identifier (STR). |
| `name` | Display name associated with the allele (STR). |

---

# Working directory

| Parameter | Description |
|-----------|-------------|
| `workDir` | Nextflow working directory containing intermediate files. Default: `${params.result}/work` (PATH). |
