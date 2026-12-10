# Strain Comparison Pipeline (Nextflow)

This pipeline performs comparative genomic analyses between strains defined in a metadata file containing sample IDs, sequence types (ST), collection years and origin. It automatically retrieves the corresponding FASTA and FASTQ files, validates the input list, and performs multiple complementary analyses : SNP comparison, and/or cgMLST analysis.

```
Pipeline_*/
├── assets/             static data (data/db/etc.) for Nextflow pipelines
├── bin/                scripts for modules files
├── config/             config files for Nextflow pipelines
├── modules/            modules files for Nextflow pipelines
├── SLURM/              sbatch scripts and config for launching Nextflow pipelines in SLURM mode
├── start_*             bash script for launching Nextflow pipelines in LOCAL mode
└── workflow_*          Nextflow main workflows
```

![Pipeline simplified DAG](../img/strain-comparison_DAG.png)

---

## Features

* Automatic discovery of input FASTQ and FASTA files.
* Integration of sample metadata.
* Flexible analysis strategies.
* Optional adapter removal.
* Optional anonymization of sample identifiers.
* `SNP calling and comparison` using Snippy and Sippy Core. Pairwise SNP comparison.
* Generation of sample overview and pairwise SNP reports (`Summary Reports`).
* `ReporTree` and GrapeTree analyses, enriched with associated metadata and NCBI cgMLST profiles.
* Produces a summary file listing all software used and their parameters (softwaresTrackfile)
* Full execution details available via `--help`

---

## Run

```bash
./start_strain_comparison.sh -d <comparison_id> [options]
```

---

## Required

* `-d, --compare` : comparison ID (ex: for "Strains_20260730", comparison_ID = 20260730)
* A TSV metadata file named `Strains_{comparison_id}.txt` in `TMP_IAI/04_CNR_Legionella/Input_analysis_nextflow` folder, in the format specified by the file `assets/COMPARISON_strains_metadata.xlsx`

## Options

#### Input / Output

* `-o, --output` : folder for results files, relevant to user 
* `-w, --work` : permanent backup folder for all output files, relevant to dev
* `-m, --tmp` : temporary backup folder for input data, removed when analysis ended

```
By default : 

/srv/net/cluqumngs/TMP_IA/04_CNR_Legionella/
├── NGS_results/
│   └── Strain_comparison/
│       └── <comparison_id>/
│           └── <YYYYMMDD>_Strain-Comparison/
│               └── results files, for User [--output]
│
│
/srv/scratch/iai/bachcl/
├── Raw_fastq/
│   └── Legionella/
│       └── Strain_comparison/
│           └── <comparison_id>/
│               └── all input files [--tmp] <== used during analysis and removed when ended
│
└── result/
    └── Legionella/
        └── Strain_comparison/
            └── <comparison_id>/
                └── <YYYYMMDD>_Strain-Comparison/
                    ├── work/ <== removed when analysis ended
                    └── all results and created files, for Dev [--work]
```

#### Preprocessing

* `-t, --adapters` : enable adaptaters trimming

  * `True` : removes Illumina TruSeq Adapters (`by default`)
  * `False` : removes only bad quality reads - QPhred and minimum length

    > Illumina TruSeq Adapter Read 1 :
    > AGATCGGAAGAGCACACGTCTGAACTCCAGTCA 
    >
    > Illumina TruSeq Adapter Read 2 :
    > AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT

#### Analysis mode

* `-z, --zoom` : enable ReporTree zoom functionality

  * `analyse` : show all samples from Strains.tsv `--meta` (`by default`)
  * `none` : disable zoom and shows default overview
  * `<sample_id>` : show selected selected sample IDs (such as `SampleA` or `SampleA,SampleB`)

* `-a, --meta` : TSV file containing metadata for all the samples

  * Path to TSV file, `by default : /srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/Input_analysis_nextflow/Strains_{comparison_id}.txt`
  * For more information about the file content, see : `assets/COMPARISON_strains_metadata.xlsx`

* `-i, --intra` : Performs the step of comparing SNPs between samples in a comparison (True, `by default`) or not (False)

* `-l, --cluster` : Performs the clustering step based on cgMLST profiles and adds the samples present in the database (True, `by default`) or not (False)

* `-n, --anonymous` : Anonymises the outputs from the various stages to remove sensitive identifiers (True) or not (False, `by default`)

#### Help to developpers

* `-c, --config` : path to a new nextflow config file, for developping new parameters

---

## Annotation (LOGS)

This part describes the annotations reported in the logs and their meaning.

### SNP-based analysis and phylogenetic tree generation

In the "1_SNPs-Intragroup" folder or in the "LOGS" folder (files beginning with "1_").

| Annotation | Description |
|---|---|
| `ONLY ONE SAMPLE` | Snippy-core was executed, but only one sequence was available in the comparison. Some output files may be incomplete or empty. |
| `NO VARIANT DETECTED` | Snippy-core was executed, but all samples are identical to the reference sequence and no variants were detected. Some output files may be incomplete or empty. |
| `NOT ENOUGH VARIANT` | Snippy-core was executed, but all samples are almost or completely identical to the reference sequence and not enough variants were detected. Some output files may be incomplete or empty. |

### cgMLST analysis 

In the "2_Clustering-cgMLST" folder or in the "LOGS" folder (files beginning with "2_").

| Annotation | Description |
|---|---|
| `SAMPLE MISSING FROM PREVIOUS` | The sample was not found in the previously generated cgMLST allele results (`previous` parameter in the configuration file). |
| `ONLY ONE ALLELIC PROFILE` | The retrieved allelic profiles are identical for all samples in the comparison. No phylogenetic tree can be generated from these profiles. |
| `NO ALLELIC PROFILE` | None of the samples in the comparison were found in the previously generated cgMLST allele results (`previous` parameter in the configuration file). |

---

## Information

* **Search rules** 

  * FASTA files are searched recursively in the provided directories, excluding any files located inside directories named exactly `scaffolds`; for each sample, only the newest matching FASTA file is selected.
  * FASTQ files are analysed recursively within the specified directories; the corresponding R1/R2 files are identified based on the file-naming conventions, and only the file with the most recent R1 is selected for each sample. Both files must be contained within the same folder to form a pair.
  * Please note that the FASTA file may not be generated from the selected FASTQ reads; in this case, a warning is written to the corresponding file in the LOG folder (files beginning with "0_").

* **SNPs comparisons**

  * SNPs comparisons are performed against the `first FASTA file found` in the metadata for the same comparison group. Therefore, the preference order follows the order of the samples as listed in the metadata file.
