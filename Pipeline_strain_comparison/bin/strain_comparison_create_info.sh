#!/usr/bin/env bash

set -euo pipefail

if [[ "$#" -ne 31 ]]; then
    echo "ERROR: 31 arguments expected, got $#" >&2
    exit 1
fi

# -------------------------
# Core paths
# -------------------------
suffix="${1}"
input_dir="${2}"
metadata="${3}"
result_dir="${4}"

# -------------------------
# Analysis strategy
# -------------------------
adapters="${5}"
anonymous="${6}"
intra_snippy="${7}"
clustering="${8}"

# -------------------------
# FASTA discovery
# -------------------------
path_fasta="${9}"
fasta_prefix="${10}"
fasta_suffix="${11}"
fasta_ext="${12}"

# -------------------------
# FASTQ discovery
# -------------------------
path_fastq="${13}"
fastq_prefix="${14}"
fastq_suffix="${15}"
fastq_ext="${16}"

# -------------------------
# FASTP
# -------------------------
min_quality="${17}"
min_length="${18}"

# -------------------------
# SNIPPY
# -------------------------
snippy_opts="${19}"

# -------------------------
# CHEWBBACA
# -------------------------
chewbbaca_set="${20}"

# -------------------------
# GRAPETREE
# -------------------------
grape_model="${21}"

# -------------------------
# REPORTREE
# -------------------------
rep_interest="${22}"
rep_site_inclusion="${23}"
rep_min_allele="${24}"
rep_max_allele="${25}"
rep_loci_called="${26}"
rep_col_metadata="${27}"
rep_col_report="${28}"
rep_model="${29}"
rep_analysis="${30}"
rep_zoom="${31}"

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
