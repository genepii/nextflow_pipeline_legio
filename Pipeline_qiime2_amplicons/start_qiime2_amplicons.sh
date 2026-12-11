#!/bin/bash

################################################################################
# Aim: Launch for Qiime2 Amplicons nextflow pipeline                           #
#                                                                              #
# Usage:  start_qiime2_amplicons.sh -d {sequencing_ID} [options]               #
################################################################################

# Stop the script as soon as a command returns a non-zero exit code
set -u

################################################################################
# Help screen
display_help() { 
 	echo "Usage: $0 -d {sequencing_ID} [options]">&2
	echo >&2
 	echo >&2
 	echo "   -d,--seq_id    [str]           SEQUENCING_ID, locally a date in format YYYYMMDD, Required" >&2
	echo >&2
 	echo "   -c,--config    [path]          nextflow config file to use, by default : 
                                                <nextflow_folder>/config/qiime2_amplicons.config" >&2
 	echo "   -i,--input     [path]          folder containing the sequencing data, by default : 
                                                /srv/net/cluqumngs/BDD_COMMUN/Illumina/FASTQ/Legionella-Amplicons-{sequencing_ID}" >&2
	echo "   -w,--work      [path]          folder where all the output files will be written, by default : 
                                                /srv/scratch/iai/bachcl/result/Legionella/23S-5S/{sequencing_ID}/{analyse_ID}_Qiime2-amplicons" >&2
 	echo "   -m,--tmp       [path]          temporary folder where the input files will be stored, by default : 
                                                /srv/scratch/iai/bachcl/Raw_fastq/Legionella/23S-5S/{sequencing_ID}" >&2
 	echo "   -s,--save      [path]          folder where the input files will be saved, by default : 
                                                /srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/Raw_fastq/23S-5S/{sequencing_ID}" >&2
 	echo "   -o,--output    [path]          folder where the final output files will be written, by default : 
                                                /srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/NGS_results/23S-5S/{sequencing_ID}/{analyse_ID}_Qiime2-amplicons" >&2
 	echo >&2
 	echo "   -pe,--paired   [True/False]    PE (True) or SE (False) Illumina sequencing, by default : True" >&2
 	echo "   -a,--all       [True/False]    analyse all the data in a single file (True) or separately (False), by default : True" >&2
 	echo "   -t,--adapters  [True/False]    remove Illumina adaptaters, by default : True" >&2
 	echo "   -e,--denoise   [True/False]    perform DADA2 denoising step (True) or VSearch Deduplicated (False), by default : False" >&2
 	echo "   -l,--classif   [str]           use blast, sklearn or vsearch for taxonomic classification, by default : sklearn" >&2
	echo >&2
 	echo "   -h, --help                     write this report and exit" >&2
    echo >&2
}

usage() {
    echo "Usage: $0 -d <seq_id> [options]"
    echo ""
    echo "Options:"
    echo "  -d, --seq_id   Sequencing ID (required)"
    echo ""
    echo "  -i, --input    Input folder"
    echo "  -c, --config   Config file"
    echo "  -o, --output   Output folder"
    echo "  -s, --save     Save folder"
    echo "  -m, --tmp      Temporary folder"
    echo "  -w, --work     Work folder"
    echo ""
    echo "  -pe, --paired  Paired-end (True/False)"
    echo "  -a, --all      One or separately (True/False)"
    echo "  -t, --adapters Remove Illumina adapters (True/False)"
    echo "  -e, --denoise  Dada2 denoising (True) or Vsearch deduplicated (False)"
    echo "  -l, --classif  Classifier choice (blast, sklearn, vsearch)"
    echo ""
    echo "  -h, --help     Help"
}

################################################################################
# Configuration
## Variables init
sequencing_id=""
config_file=""
input_folder=""
output_folder_prefix=""
save_folder_prefix=""
tmp_folder_prefix=""
work_folder_prefix=""
paired_end=""
denoising=""
all_in_one=""
adapters=""
analyse_id=""

## Variables fixed
analyse_id=$(date +%Y%m%d)
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mail_sender=$(getent passwd "${USER}" | cut -d ':' -f 5)
mailing_list="christophe.ginevra@chu-lyon.fr,camille.jacqueline@chu-lyon.fr,aurelie.peticca@chu-lyon.fr,GHE.CNR-LEGIO@chu-lyon.fr"
# mailing_list="aurelie.peticca@chu-lyon.fr"


## Default values
config_file="${script_dir}/config/qiime2_amplicons.config"

output_folder_prefix="/srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/NGS_results/23S-5S"
save_folder_prefix="/srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/Raw_fastq/23S-5S"
tmp_folder_prefix="/srv/scratch/iai/bachcl/Raw_fastq/Legionella/23S-5S"
work_folder_prefix="/srv/scratch/iai/bachcl/result/Legionella/23S-5S"
paired_end="true"
all_in_one="true"
adapters="true"
denoising="false"
classifier="sklearn"


## User values
### Check args presence
if [ $# -eq 0 ]; then
    echo "ERROR: --seq_id is Required"
    usage
	echo ""
    exit 1
fi

### Parsing loop
while [ $# -gt 0 ]; do
    case "$1" in

        -d|--seq_id)
            sequencing_id="${2:?ERROR: missing value for --seq_id}"
            shift 2
            ;;

        -c|--config)
            config_file="${2:?ERROR: missing value for --config}"
            shift 2
            ;;

        -i|--input)
            input_folder="${2:?ERROR: missing value for --input}"
            shift 2

            # Check for FASTQ files
            if ! compgen -G "${input_folder}"/*.fastq > /dev/null && \
            ! compgen -G "${input_folder}"/*.fastq.gz > /dev/null; then
                echo "ERROR: No FASTQ files found in input folder: ${input_folder}" >&2
                exit 1
            fi
            ;;

        -o|--output)
            output_folder_prefix="${2:?ERROR: missing value for --output}"
            shift 2
            ;;

        -s|--save)
            save_folder_prefix="${2:?ERROR: missing value for --save}"
            shift 2
            ;;

        -m|--tmp)
            tmp_folder_prefix="${2:?ERROR: missing value for --tmp}"
            shift 2
            ;;

        -w|--work)
            work_folder_prefix="${2:?ERROR: missing value for --work}"
            shift 2
            ;;

        -pe|--paired)
            paired_end="${2:?ERROR: missing value for --paired}"
            shift 2
            ;;

        -a|--all)
            all_in_one="${2:?ERROR: missing value for --all}"
            shift 2
            ;;

        -t|--adapters)
            adapters="${2:?ERROR: missing value for --adapters}"
            shift 2
            ;;

        -e|--denoise)
            denoising="${2:?ERROR: missing value for --denoise}"
            shift 2
            ;;

        -l|--classif)
            classifier="${2:?ERROR: missing value for --classif}"
            if [[ "$classifier" != "blast" && "$classifier" != "vsearch" && "$classifier" != "sklearn" ]]; then
                echo "ERROR: invalid value for --classif (must be blast, vsearch or sklearn)" >&2
                exit 1
            fi
            shift 2
            ;;

        -h|--help)
            display_help
            exit 0
            ;;

        --)
            shift
            break
            ;;

        -*)
            echo "ERROR: Unknown option: $1" >&2
            usage
            exit 1
            ;;

        *)
            echo "ERROR: Unexpected argument: $1" >&2
            usage
            exit 1
            ;;
    esac
done

### Required argument check
if [[ -z "${sequencing_id}" ]]; then
    echo "ERROR: --seq_id is Required"
    usage
	echo ""
    exit 1
fi

## Generate folder names
if [[ -z "${input_folder}" ]]; then
    input_folder="/srv/net/cluqumngs/BDD_COMMUN/Illumina/FASTQ/Legionella-Amplicons-${sequencing_id}"
fi
output_folder="${output_folder_prefix}/${sequencing_id}/${analyse_id}_Qiime2-amplicons-${classifier}"
save_folder="${save_folder_prefix}/${sequencing_id}"
tmp_folder="${tmp_folder_prefix}/${sequencing_id}"
work_folder="${work_folder_prefix}/${sequencing_id}/${analyse_id}_Qiime2-amplicons-${classifier}/work"
result_folder="${work_folder_prefix}/${sequencing_id}/${analyse_id}_Qiime2-amplicons-${classifier}"


################################################################################
# start script
## Variables for launching nextflow
pipeline_file="${script_dir}/workflow_qiime2_amplicons.nf"
nf_exec="${script_dir}/../nextflow_25.10.4"
nextflow_error_log="${result_folder}/LOGS/nextflow_${sequencing_id}_${analyse_id}.log"

echo "START ---------------------------------------------------------------------------------------------------------------------"
echo ""

## Copy raw data from input server to calculation engine
echo "--- SAVING INPUT DATA -----------------------------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

mkdir -p "${tmp_folder}"
rsync -avQ --ignore-existing \
    --include='*.fastq' \
    --include='*.fastq.gz' \
    --exclude='*' \
    "${input_folder}/" "${tmp_folder}/"
echo ""
chmod -R 777 "${tmp_folder}" 2>/dev/null

echo "--- FINISHED - to TMP FOLDER ----------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

## Copy raw data from input server to storage server
mkdir -p "${save_folder}"
rsync -avQ --ignore-existing \
    --include='*.fastq' \
    --include='*.fastq.gz' \
    --exclude='*' \
    "${input_folder}/" "${save_folder}/"
echo ""
chmod -R 777 "${save_folder}" 2>/dev/null

echo "--- FINISHED - to SAVE FOLDER ---------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

## Start Qiime2 analysis
echo "--- QIIME2 AMPLICONS ANALYSIS STARTING ------------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

### Notification
mail_body=$(cat <<EOF
Bonjour,

Ceci est un message automatique généré par le pipeline QIIME2-Amplicons.
Merci de ne pas répondre à cet e-mail.

L'analyse QIIME2-Amplicons du run Legionella-Amplicons-${sequencing_id} vient de débuter.

Informations sur l'analyse
- Pipeline : QIIME2-Amplicons
- Organisme : Legionella-Amplicons
- Run : ${sequencing_id}
- Statut : En cours
- Date de lancement : $(date '+%d/%m/%Y %H:%M:%S')
- Serveur : $(hostname)
- Utilisateur ayant lancé l'analyse : ${mail_sender}

Une fois l'analyse terminée, les résultats seront disponibles dans le dossier suivant :
${output_folder}

Un nouvel e-mail sera envoyé à la fin de l'analyse.

Cordialement,
Le pipeline QIIME2-Amplicons
EOF
)
echo -e "${mail_body}" \
    | mail -a "Content-Type: text/plain; charset=UTF-8" \
        -s "DEBUT : QIIME2-Amplicons Legionella-Amplicons-${sequencing_id} (email automatique)" ${mailing_list}


if ! k5start -U -f /home/chu-lyon.fr/ginevrach/login.kt \
    -- "${nf_exec}" \
    -C "${config_file}" \
    run "${pipeline_file}" \
    --suffix "${sequencing_id}" \
    --input_dir "${tmp_folder}" \
    -w "${work_folder}" \
    -profile local \
    --result "${result_folder}" \
    --paired_end "${paired_end}" \
    --all_in_one "${all_in_one}" \
    --adapters "${adapters}" \
    --classifier "${classifier}" \
    --denoising "${denoising}" \
    -with-trace "${result_folder}/LOGS/nextflow_${sequencing_id}_${analyse_id}.txt" \
    -with-report "${result_folder}/LOGS/nextflow_${sequencing_id}_${analyse_id}.html" \
    2>&1 | tee "${nextflow_error_log}"
then
    nextflow_status=0
else
    nextflow_status=${PIPESTATUS[0]}
fi

### Notification
if [[ "${nextflow_status}" -ne 0 ]]; then

    echo "ERROR: QIIME2-Amplicons analysis has failed (exit code: ${nextflow_status})" >&2
    mail_body=$(cat <<EOF
Bonjour,

Ceci est un message automatique généré par le pipeline QIIME2-Amplicons.
Merci de ne pas répondre à cet e-mail.

L'analyse QIIME2-Amplicons du run Legionella-Amplicons-${sequencing_id} a échoué.

Informations sur l'analyse :
- Pipeline : QIIME2-Amplicons
- Organisme : Legionella-Amplicons
- Run : ${sequencing_id}
- Statut : Échec
- Code de sortie : ${nextflow_status}
- Date d'échec : $(date '+%d/%m/%Y %H:%M:%S')
- Serveur : $(hostname)
- Utilisateur ayant lancé l'analyse : ${mail_sender}

Informations de diagnostic :
- Serveur : $(hostname)
- Fichier de log : ${nextflow_error_log}

L'analyse n'a pas pu être menée à son terme.
Veuillez consulter le fichier de log indiqué ci-dessus pour identifier l'origine de l'erreur.

Cordialement,
Le pipeline QIIME2-Amplicons


----------------------------------------------------------------------
100 dernières lignes de sortie Nextflow :
----------------------------------------------------------------------


$(tail -n 100 "${nextflow_error_log}")

EOF
)

    echo -e "${mail_body}" \
        | mail -a "Content-Type: text/plain; charset=UTF-8" \
            -s "ECHEC : QIIME2-Amplicons Legionella-Amplicons-${sequencing_id} (email automatique)" \
            ${mailing_list}

    exit "${nextflow_status}"
fi

chmod -R 777 "${result_folder}" 2>/dev/null

echo "--- FINISHED --------------------------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

# Copy results from calculation engine to storage server
echo "--- SAVING OUTPUT DATA and REMOVING TMP DATA ------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

## Synchronising every files/folders, dev and work not needed
mkdir -p "${output_folder}"
rsync -avQ \
    --exclude='dev' \
    --exclude='work' \
    "$result_folder/" "$output_folder/"
echo ""
chmod -R 777 "${output_folder}" 2>/dev/null

echo "--- FINISHED - to SAVE FOLDER ---------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

## Remove results from calculation engine
echo "Deleting... ${work_folder}"
rm -fr "${work_folder}"
rm -fr "${result_folder}/dev/0-1_Trimmed" # Warning: Delete Trimmed Reads for space
echo "Deleting... ${tmp_folder}"
rm -fr "${tmp_folder}"

echo "--- FINISHED - to DELETE --------------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

### Notification
mail_body=$(cat <<EOF
Bonjour,

Ceci est un message automatique généré par le pipeline QIIME2-Amplicons.
Merci de ne pas répondre à cet e-mail.

L'analyse QIIME2-Amplicons du run Legionella-Amplicons-${sequencing_id} est terminée.

Informations sur l'analyse
- Pipeline : QIIME2-Amplicons
- Organisme : Legionella-Amplicons
- Run : ${sequencing_id}
- Statut : Terminé
- Date de fin : $(date '+%d/%m/%Y %H:%M:%S')
- Serveur : $(hostname)
- Utilisateur ayant lancé l'analyse : ${mail_sender}

Les résultats de l'analyse sont désormais disponibles dans le dossier suivant :
${output_folder}

Cordialement,
Le pipeline QIIME2-Amplicons
EOF
)
echo -e "${mail_body}" \
    | mail -a "Content-Type: text/plain; charset=UTF-8" \
        -s "FIN : QIIME2-Amplicons Legionella-Amplicons-${sequencing_id} (email automatique)" ${mailing_list}

echo "END -----------------------------------------------------------------------------------------------------------------------"
