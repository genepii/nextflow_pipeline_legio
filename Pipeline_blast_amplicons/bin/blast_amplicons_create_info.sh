#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 34 ]; then
    echo "ERROR: 34 arguments expected, got $#"
    exit 1
fi

# -------------------------
# Arguments
# -------------------------
pipeline_version="${1}"
suffix="${2}"

input_dir="${3}"
result_dir="${4}"

paired_end="${5}"
adapters="${6}"
decontamination="${7}"
downsampling="${8}"
kraken2_assign="${9}"

min_quality="${10}"
min_length="${11}"

bbwrap_ref="${12}"
bbwrap_min_id="${13}"
bbwrap_max_indel="${14}"
bbwrap_bwr="${15}"
bbwrap_bw="${16}"
bbwrap_min_hits="${17}"
bbwrap_qtrim="${18}"
bbwrap_trimq="${19}"
bbwrap_qin="${20}"
bbwrap_path="${21}"

bbtools_downsampled="${22}"

kraken2_db="${23}"

min_overlap="${24}"
max_overlap="${25}"
dovetail_overlap="${26}"

blast_db="${27}"
perc_id="${28}"
loose_id="${29}"
query_cov="${30}"
loose_cov="${31}"
min_qlen="${32}"
loose_qlen="${33}"
delta="${34}"

software_track_file="pipeline_${suffix}.txt"

# -------------------------
# File content
# -------------------------
{
echo "BLAST - AMPLICONS PIPELINE CONFIGURATION"
echo ""

echo "Generated: $(date '+%d/%m/%Y %H:%M:%S')"
echo "Pipeline version: ${pipeline_version}"
echo ""

echo "GENERAL SETTINGS"
echo "Sequencing ID : ${suffix}"
echo "Input folder  : ${input_dir}"
echo "Output folder : ${result_dir}"
echo ""

echo "ANALYSIS STRATEGY"
echo "Paired-end        : ${paired_end}"
echo "Adapters trimming : ${adapters}"
echo "Decontamination   : ${decontamination}"
echo "Downsampling      : ${downsampling}"
echo "Kraken2 assign    : ${kraken2_assign}"
echo ""

echo "FASTP FILTERING - trimming"
echo "Phred Score Qual. : ${min_quality}"
echo "Length min        : ${min_length}"
echo ""

echo "BBWRAP MAPPING - decontamination (used if true)"
echo "Reference     : ${bbwrap_ref}         //if empty, DB path used"
echo "Min identity  : ${bbwrap_min_id}"
echo "Max indel     : ${bbwrap_max_indel}"
echo "BWR           : ${bbwrap_bwr}"
echo "BW            : ${bbwrap_bw}"
echo "Min hits      : ${bbwrap_min_hits}"
echo "Qtrim         : ${bbwrap_qtrim}"
echo "TrimQ         : ${bbwrap_trimq}"
echo "Qin           : ${bbwrap_qin}"
echo "DB path       : ${bbwrap_path}"
echo ""

echo "DOWNSAMPLING (used if true)"
echo "Fraction : ${bbtools_downsampled}"
echo ""

echo "KRAKEN2 - taxonomic assignation (used if true)"
echo "Database : ${kraken2_db}"
echo ""

echo "MERGED READS - fastq to fasta"
echo "Min. overlapping      : ${min_overlap}"
echo "Max. overlapping      : ${max_overlap}"
echo "Dovetail overlapping  : ${dovetail_overlap}"
echo ""

echo "BLAST - amplicons identification"
echo "Database              : ${blast_db}"
echo "%identity strict      : ${perc_id}"
echo "%identity loose       : ${loose_id}"
echo "%coverage strict      : ${query_cov}"
echo "%coverage loose       : ${loose_cov}"
echo "Min. qlength strict   : ${min_qlen}"
echo "Min. qlength loose    : ${loose_qlen}"
echo "Max bitscore          : ${delta}"
echo ""

echo "--------------------------------------------------------------------------------"
echo "CONFIGURATION COMPLETE"
echo ""

} > "$software_track_file"