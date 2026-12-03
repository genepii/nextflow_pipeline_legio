#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --mem=5G
#SBATCH --cpus-per-task=1
#SBATCH --gres=submitter:1
#SBATCH --output=/srv/net/cluqumngs/TMP_IAI/redmine/65198/Assembly-MLST_%j.out
#SBATCH --error=/srv/net/cluqumngs/TMP_IAI/redmine/65198/Assembly-MLST_%j.err
#SBATCH --comment="Assembly MLST pipeline, SLURM out in redmine/65198"
#SBATCH --job-name=Assembly-MLST
#SBATCH --partition=diag_iai
#SBATCH --nodelist=di6182su
#SBATCH --account=iai
#SBATCH --constraint=public,dump

set -e

### include/nextflow-conf.bash ###

# In local storage allocated by SLURM 
cd ${SCRATCH}

################################################################################
#                                                                              #
# MLST-assembly.sbatch version 1                                               #
#                                                                              #
# Aurelie PETICCA, last update: 2026-08                                        #
# Christophe GINEVRA                                                           #
#                                                                              #
# Aim: SLURM launch for Assembly + MLST nextflow pipeline                      #
#                                                                              #
# Usage:  sbatch MLST-assembly.sbatch -S NGS-WEB_serie [options]               #
# WARNING : if launched via NGS-WEB, only the copy in /NGS-WEB/ is used        #
#                                                                              #
################################################################################

# Help screen
display_help() { 
    echo "Usage: sbatch MLST-assembly.sbatch -S NGS-WEB_serie [options]" >&2
    echo >&2
    echo >&2
    echo "   -S             [str]           NGS-WEB series, ends with date in format YYYYMMDD (required)" >&2
    echo "   -c             [path]          nextflow config file to use, by default : 
                                                <nextflow_folder>/config/assembly_mlst.config" >&2
    echo >&2
    echo "   -h                             print this help message and exit" >&2
    echo >&2
}

usage() {
    echo "Usage: sbatch MLST-assembly.sbatch -S <YYYYMMDD> [options]" >&2
    echo >&2
    echo "Options:" >&2
    echo "  -S             NGS-WEB series (required)" >&2
    echo "  -c             Config file" >&2
    echo "  -h             Show help" >&2
}

################################################################################
# Configuration
## Variables init
ngsweb_id=""
script_dir=""
config_file=""
pipeline_nf=""
nf_exec=""

## Nextflow default values
script_dir="${DEPOT}/pipelines/nextflow_pipeline_legio/Pipeline_assembly_mlst/SLURM"

config_file="${script_dir}/config/assembly_mlst.config"
pipeline_nf="${script_dir}/../workflow_assembly_mlst.nf"
dump_nf="${script_dir}/dump_params.nf"
nf_exec="${script_dir}/../../nextflow_25.10.4"

### Dynamic Nextflow configuration
nextflow-conf > "${SCRATCH}/SLURM.conf"

## User values
### Check args presence
if [ $# -eq 0 ]; then
    echo "ERROR: NGS-WEB sequencing ID is required" >&2
    usage >&2
    echo >&2
    exit 1
fi

### Parsing loop
while getopts ":S:hc:" opt; do
    case ${opt} in
    S)
        # Name of the NGS-WEB series from which to retrieve the FASTQ files
        ngsweb_serie="${OPTARG}"
        # Extract last 8 characters
        ngsweb_id="${ngsweb_serie: -8}"
        ;;
    h)
        # Help option
        display_help
        exit 0
        ;;
    c)
        # Config file for dev
        config_file="${OPTARG}"
        ;;
    :)
        echo "ERROR: Option -${OPTARG} requires an argument" >&2
        exit 1
        ;;
    \?)
        echo "ERROR: Unknown option -${OPTARG}" >&2
        usage
        exit 1
        ;;
    esac
done

### Required argument check
if [[ -z "${ngsweb_serie}" ]]; then
    echo "ERROR: NGS-WEB serie ID is required" >&2
    usage
    echo >&2
    exit 1
elif [[ ! "$ngsweb_id" =~ ^[0-9]{8}$ ]]; then
    echo "Error: NGS-WEB serie ID must end with 8 digits (got: $ngsweb_serie)" >&2
    usage
    echo >&2
    exit 1
fi

## Retrieving paths from nextflow config, contains "="
mapfile -t paths < <(
    "${nf_exec}" run "${dump_nf}" \
        -c "${config_file}" \
        --suffix "${ngsweb_id}" \
        -profile local \
        2>&1 | grep -E '^.*=' | cut -d= -f2-
)
input_folder="${paths[0]}"
output_folder="${paths[1]}"
save_folder="${paths[2]}"
# tmp_folder="${paths[3]}"
# work_folder="${paths[4]}"
result_folder="${paths[5]}"
analyse_id="${paths[6]}"
partition_folder="${paths[7]}"
metadata_user="${paths[8]}"
db_save="${paths[9]}"
copy_folder_db="${paths[10]}"

tmp_folder=${TMPDIR}/${ngsweb_id}/${analyse_id}_Assembly-MLST/data
work_folder=${TMPDIR}/${ngsweb_id}/${analyse_id}_Assembly-MLST/work

### If path empty error
for d in "${input_folder}" "${output_folder}" "${save_folder}" "${tmp_folder}" "${work_folder}" "${result_folder}"; do
    if [[ -z "$d" ]]; then
        echo "ERROR: One of the required paths is empty" >&2
        echo "     input_folder/input_dir   : ${input_folder}" >&2
        echo "     output_folder/output_dir : ${output_folder}" >&2
        echo "     save_folder/save_dir     : ${save_folder}" >&2
        echo "     tmp_folder/tmp_dir       : ${tmp_folder}" >&2
        echo "     work_folder/workDir      : ${work_folder}" >&2
        echo "     result_folder/result     : ${result_folder}" >&2
        echo >&2
        exit 1
    fi
done

### Create output paths
for d in "${output_folder}" "${save_folder}" "${tmp_folder}" "${work_folder}" "${result_folder}"; do
    mkdir -p "${d}" && chmod -R 777 "${d}" || true
done

### Check input_folder exists
if [[ ! -d "${input_folder}" ]]; then
    echo "ERROR: input_folder/input_dir does not exist: ${input_folder}" >&2
    echo "     Please verify the path and consider re-downloading the data." >&2
    exit 1
fi

## Check Metadata file
if [[ ! -f "${metadata_user}" ]]; then
    echo "ERROR: file not found ${metadata_user}" >&2
    exit 1
fi

### Check if TSV
header=$(head -n1 "${metadata_user}")
[[ "${header}" == *$'\t'* ]] || {
    echo "ERROR: ${metadata_user} is not a TSV file." >&2
    exit 1
}

### Check columns needed
for col in ID Year Origin; do
    grep -qw "${col}" <<< "$(tr '\t' '\n' <<< "${header}")" || {
        echo "ERROR: Missing column '${col}' in ${metadata_user}" >&2
        exit 1
    }
done

### Check metadata column consistency
awk -F'\t' '
    NR == 1 {
        header_cols = NF
        next
    }
    NF > header_cols {
        printf "ERROR: Metadata line %d contains %d columns, but the header contains only %d columns\n", NR, NF, header_cols > "/dev/stderr"
        exit 1
    }
' "${metadata_user}" || exit 1

### Check FASTQs against metadata
valid_ids=$(tail -n +2 "${metadata_user}" | cut -f1 | tr '\n' '|' | sed 's/|$//')
while read -r f; do
    base=$(basename "${f}")
    sample=${base%%_*}

    echo "${valid_ids}" | grep -qw "${sample}" || {
        echo "ERROR: FASTQ sample '${sample}' not found in Metadata file" >&2
        exit 1
    }
done < <(find "${input_folder}" -maxdepth 1 -type f \( -name "*_R1.fastq" -o -name "*_R1.fastq.gz" \))


################################################################################
# start script
echo "START ---------------------------------------------------------------------------------------------------------------------"
echo

## Copy raw data from input server to calculation engine
echo "--- SAVING INPUT DATA -----------------------------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo

rsync -avQ --ignore-existing \
    --include='*.fastq' \
    --include='*.fastq.gz' \
    --exclude='*' \
    "${input_folder}/" "${tmp_folder}/"
echo
chmod -R 777 "${tmp_folder}" || true

echo "--- FINISHED - to TMP FOLDER ----------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo

## Copy raw data from input server to storage server
rsync -avQ --ignore-existing \
    --include='*.fastq' \
    --include='*.fastq.gz' \
    --exclude='*' \
    "${input_folder}/" "${save_folder}/"
echo
chmod -R 777 "${save_folder}" || true

echo "--- FINISHED - to SAVE FOLDER ---------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo

## Start Assembly + MLST analysis
echo "--- ASSEMBLY + MLST ANALYSIS STARTING -------------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo

### Notification
# echo "L'analyse ASSEMBLY + MLST du run Legionella-${ngsweb_id} est en cours" \
# | mail -s "Analyse ASSEMBLY + MLST Legionella-${ngsweb_id}" christophe.ginevra@chu-lyon.fr GHE.CNR-LEGIO@chu-lyon.fr

"${nf_exec}" run \
    "${pipeline_nf}" \
    -c "${config_file}" \
    -c "${SCRATCH}/SLURM.conf" \
    -w "${work_folder}" \
    --input_dir "${tmp_folder}" \
    --suffix "${ngsweb_id}" \
    -profile slurm \
    -with-trace "${result_folder}/LOGS/nextflow_${ngsweb_id}.txt" \
    -with-report "${result_folder}/LOGS/nextflow_${ngsweb_id}.html"

chmod -R 777 "${result_folder}" || true

echo "--- FINISHED --------------------------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo

# Copy results from calculation engine to storage server
echo "--- SAVING OUTPUT DATA and REMOVING TMP DATA ------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo

## Synchronising every files/folders, dev and work not needed
rsync -avQ \
    --exclude='dev' \
    --exclude='work' \
    "${result_folder}/" "${output_folder}/"
echo
chmod -R 777 "${output_folder}" || true

## Backup and replace changed files only (ReporTree DB)
if [[ "${db_save}" == "true" || "${db_save}" == "True" ]]; then
    timestamp=$(date +"%Y%m%d-%H%M")
    shopt -s nullglob
    for src in "${result_folder}"/dev/Rsync/*.tsv; do
        [[ -s "${src}" ]] || continue
        dst="${partition_folder}/$(basename "${src}")"

        [[ -f "${dst}" ]] && cmp -s "${src}" "${dst}" && continue

        if [[ -f "${dst}" ]]; then
            mkdir -p "${partition_folder}/OLD/${timestamp}"
            mv "${dst}" "${partition_folder}/OLD/${timestamp}/"
            chmod -R 777 "${partition_folder}/OLD/${timestamp}" || true
        fi

        cp "${src}" "${dst}"
        chmod -R 777 "${dst}" || true
    done
    echo ""

    ### For manual use by biologists (ReporTree DB + all nwk trees)
    mkdir -p "${copy_folder_db}/cgMLST" || true
    rsync -avcQ \
        --exclude='*/' \
        "${partition_folder}/" "${copy_folder_db}/cgMLST/"
    rsync -avcQ \
        --include='*.nwk' \
        --exclude='*' \
        "${result_folder}/dev/Rsync/" "${copy_folder_db}/cgMLST/"
    chmod -R 777 "${copy_folder_db}/cgMLST" || true
fi

echo "--- FINISHED - to SAVE FOLDER ---------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo

## Remove results from calculation engine
echo "Deleting... ${work_folder}"
rm -rf "${work_folder}"
rm -rf "${result_folder}/dev/0-1_Trimmed" # Warning: Delete Trimmed Reads for space
rm -rf "${result_folder}/dev/Rsync"       # Warning: Delete partitions.tsv / alleles.tsv after Rsync
echo "Deleting... ${tmp_folder}"
rm -rf "${tmp_folder}"

echo "--- FINISHED - to DELETE --------------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo

### Notification
# echo "L'analyse ASSEMBLY + MLST du run Legionella-${ngsweb_id} est disponible ici : ${output_folder}" \
# | mail -s "Analyse ASSEMBLY + MLST Legionella-${ngsweb_id}" christophe.ginevra@chu-lyon.fr GHE.CNR-LEGIO@chu-lyon.fr

echo "END -----------------------------------------------------------------------------------------------------------------------"
