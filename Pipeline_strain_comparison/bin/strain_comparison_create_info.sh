#!/usr/bin/env bash

set -euo pipefail

if [[ "$#" -ne 32 ]]; then
    echo "ERROR: 32 arguments expected, got $#" >&2
    exit 1
fi

# -------------------------
# Core paths
# -------------------------
pipeline_version="${1}"
suffix="${2}"
input_dir="${3}"
metadata="${4}"
result_dir="${5}"

# -------------------------
# Analysis strategy
# -------------------------
adapters="${6}"
anonymous="${7}"
intra_snippy="${8}"
clustering="${9}"

# -------------------------
# FASTA discovery
# -------------------------
path_fasta="${10}"
fasta_prefix="${11}"
fasta_suffix="${12}"
fasta_ext="${13}"

# -------------------------
# FASTQ discovery
# -------------------------
path_fastq="${14}"
fastq_prefix="${15}"
fastq_suffix="${16}"
fastq_ext="${17}"

# -------------------------
# FASTP
# -------------------------
min_quality="${18}"
min_length="${19}"

# -------------------------
# SNIPPY
# -------------------------
snippy_opts="${20}"

# -------------------------
# CHEWBBACA
# -------------------------
chewbbaca_set="${21}"

# -------------------------
# GRAPETREE
# -------------------------
grape_model="${22}"

# -------------------------
# REPORTREE
# -------------------------
rep_interest="${23}"
rep_site_inclusion="${24}"
rep_min_allele="${25}"
rep_max_allele="${26}"
rep_loci_called="${27}"
rep_col_metadata="${28}"
rep_col_report="${29}"
rep_model="${30}"
rep_analysis="${31}"
rep_zoom="${32}"

# -------------------------
# Output
# -------------------------
software_track_file="pipeline_${suffix}.txt"

# -------------------------
# Format boolean values
# -------------------------
format_flag() {
    if [[ "$1" == "true" ]]; then
        printf 'Enabled'
    elif [[ "$1" == "false" ]]; then
        printf 'Disabled'
    else
        printf '%s' "$1"
    fi
}

# -------------------------
# File content
# -------------------------
{
    echo "LEGIONELLA STRAIN COMPARISON CONFIGURATION"
    echo "================================================================================"
    echo ""
    echo "Generated: $(date '+%d/%m/%Y %H:%M:%S %Z')"
    echo "Pipeline version: ${pipeline_version}"
    echo ""

    echo "GENERAL SETTINGS"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Input folder" "$input_dir"
    printf "%-28s: %s\n" "Metadata file" "$metadata"
    printf "%-28s: %s\n" "Output folder" "$result_dir"
    printf "%-28s: %s\n" "Suffix" "$suffix"
    echo ""

    echo "ANALYSIS STRATEGY"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Adapters trimming" "$(format_flag "$adapters")"
    printf "%-28s: %s\n" "Anonymous identifiers" "$(format_flag "$anonymous")"
    printf "%-28s: %s\n" "Intra-ST Snippy" "$(format_flag "$intra_snippy")"
    printf "%-28s: %s\n" "Clustering" "$(format_flag "$clustering")"
    echo ""

    echo "FASTA DISCOVERY"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Search paths" "$path_fasta"
    printf "%-28s: %s\n" "Filename prefix" "$fasta_prefix"
    printf "%-28s: %s\n" "Filename suffix" "$fasta_suffix"
    printf "%-28s: %s\n" "File extensions" "$fasta_ext"
    echo ""

    echo "FASTQ DISCOVERY"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Search paths" "$path_fastq"
    printf "%-28s: %s\n" "Filename prefix" "$fastq_prefix"
    printf "%-28s: %s\n" "Filename suffix patterns" "$fastq_suffix"
    printf "%-28s: %s\n" "File extensions" "$fastq_ext"
    echo ""

    echo "FASTP FILTERING"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Minimum quality" "$min_quality"
    printf "%-28s: %s\n" "Minimum length" "$min_length"
    echo ""

    echo "SNIPPY VARIANT CALLING"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Additional options" "$snippy_opts"
    echo ""

    echo "CHEWBBACA CONFIGURATION"
    echo "--------------------------------------------------------------------------------"
    printf '%s\n' "$chewbbaca_set"
    echo ""

    echo "GRAPETREE"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Clustering model" "$grape_model"
    echo ""

    echo "REPORTREE"
    echo "--------------------------------------------------------------------------------"
    printf "%-28s: %s\n" "Interest threshold" "$rep_interest"
    printf "%-28s: %s\n" "Site inclusion threshold" "$rep_site_inclusion"
    printf "%-28s: %s\n" "Minimum allele distance" "$rep_min_allele"
    printf "%-28s: %s\n" "Maximum allele distance" "$rep_max_allele"
    printf "%-28s: %s\n" "Loci called cutoff" "$rep_loci_called"
    printf "%-28s: %s\n" "Metadata column" "$rep_col_metadata"
    printf "%-28s: %s\n" "Report columns" "$rep_col_report"
    printf "%-28s: %s\n" "Analysis mode" "$rep_analysis"
    printf "%-28s: %s\n" "Zoom on" "$rep_zoom"
    echo ""

    echo "CONFIGURATION COMPLETE"
    echo ""
    echo "================================================================================"
    echo "SOFTWARE VERSIONS"
    echo ""

} > "$software_track_file"

echo "Configuration report generated: ${software_track_file}"
