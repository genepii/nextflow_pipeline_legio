#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 32 ]; then
    echo "ERROR: 32 arguments expected, got $#"
    exit 1
fi

# -------------------------
# Arguments
# -------------------------
pipeline_version="${1}"
input_dir="${2}"
result_dir="${3}"
suffix="${4}"

paired_end="${5}"
all_in_one="${6}"
adapters="${7}"
denoising="${8}"

min_quality="${9}"
min_length="${10}"

trim_left_f="${11}"
trim_left_r="${12}"
trunc_len_f="${13}"
trunc_len_r="${14}"
reads_learn="${15}"
fold_parents="${16}"

trunc_qual="${17}"
min_overlap="${18}"
max_diffs="${19}"
min_mergelenght="${20}"

db="${21}"
reads="${22}"
taxa="${23}"

sklearn_confidence="${24}"
blast_identity="${25}"
blast_maxaccepts="${26}"
blast_query_cov="${27}"
vsearch_identity="${28}"
vsearch_maxaccepts="${29}"
vsearch_query_cov="${30}"
classifier="${31}"

kraken_db="${32}"

software_track_file="pipeline_${suffix}.txt"

# -------------------------
# File content
# -------------------------
{
echo "QIIME2 - AMPLICONS ANALYSIS CONFIGURATION"
echo ""

echo "Generated: $(date '+%d/%m/%Y %H:%M:%S')"
echo "Pipeline version: ${pipeline_version}"
echo ""

echo "GENERAL SETTINGS"
echo "Input folder  : ${input_dir}"
echo "Output folder : ${result_dir}"
echo "Suffix        : ${suffix}"
echo ""

echo "ANALYSIS STRATEGY"

if [ "${paired_end}" = true ]; then
    echo "Sequencing type           : Paired-end (PE)"
else
    echo "Sequencing type           : Single-end (SE)"
fi

if [ "${all_in_one}" = true ]; then
    echo "Sample handling           : All samples processed together"
else
    echo "Sample handling           : Samples processed separately"
fi

if [ "${adapters}" = true ]; then
    echo "Adapters                  : Enabled"
else
    echo "Adapters                  : Disabled"
fi

if [ "${denoising}" = true ]; then
    echo "Data Processing           : Denoising (DADA2)"
else
    echo "Data Processing           : Deduplicating (VSearch)"
fi

echo "Classifier used           : ${classifier}"

echo ""

echo "FASTP FILTERING - trimming"
echo "Phred Score Qual. : ${min_quality}"
echo "Length min        : ${min_length}"
echo ""

echo "KRAKEN - identification"
echo "Database          : ${kraken_db}"
echo ""

echo "DADA2 DENOISING"
echo "Trim left forward : ${trim_left_f} (not used if 0)"
echo "Trim left reverse : ${trim_left_r} (not used if 0)"
echo "Trunc length F    : ${trunc_len_f}"
echo "Trunc length R    : ${trunc_len_r}"
echo "Reads for model   : ${reads_learn}"
echo "Fold parents      : ${fold_parents}"
echo ""

echo "VSEARCH DEDUPLICATING"
echo "Trim base quality : ${trunc_qual} (not used if 0)"
echo "Min. overlapping  : ${min_overlap}"
echo "Max. base diff    : ${max_diffs}"
echo "Min. final length : ${min_mergelenght}"
echo ""

echo "CLASSIFIER TRAINING"
echo "Database          : ${db}"
echo "Reference reads   : ${reads}"
echo "Taxonomy file     : ${taxa}"
echo ""

echo "SKLEARN CLASSIFICATION - taxonomic classification (if sklearn classifier)"
echo "sklearn confidence threshold : ${sklearn_confidence}"
echo ""

echo "BLAST CLASSIFICATION - taxonomic classification (if blast classifier)"
echo "Min. Identity percent : ${blast_identity}"
echo "Max. number of hits   : ${blast_maxaccepts}"
echo "Min. query Coverage   : ${blast_query_cov}"
echo ""

echo "VSEARCH CLASSIFICATION - taxonomic classification (if vsearch classifier)"
echo "Min. Identity percent : ${vsearch_identity}"
echo "Max. number of hits   : ${vsearch_maxaccepts}"
echo "Min. query Coverage   : ${vsearch_query_cov}"
echo ""

echo "CONFIGURATION COMPLETE"
echo ""
echo "--------------------------------------------------------------------------------"
echo "SOFTWARES VERSION"
echo ""

} > "$software_track_file"