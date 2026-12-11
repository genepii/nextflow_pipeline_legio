#!/bin/bash

################################################################################
# Aim: Launch for Comparison of Lp strains nextflow pipeline                   #
#                                                                              #
# Usage:  start_strain_comparison.sh -d {comparison_ID} [options]              #
################################################################################

# Stop the script as soon as a command returns a non-zero exit code
set -u

################################################################################
# Help screen
display_help() { 
 	echo "Usage: $0 -d {comparison_ID} [options]" >&2
	echo >&2
 	echo >&2
 	echo "   -d,--compare   [str]           COMPARISON_ID, required" >&2
	echo >&2
 	echo "   -c,--config    [path]          nextflow config file to use, by default :
                                                <nextflow_folder>/config/strain_comparison.config" >&2
 	echo "   -w,--work      [path]          folder where all the temporary files will be written, by default :
                                                /srv/scratch/iai/bachcl/result/Legionella/Strain_comparison/{comparison_ID}/{analyse_id}_Strain-Comparison" >&2
 	echo "   -m,--tmp       [path]          temporary folder where the input files will be stored, by default : 
                                                /srv/scratch/iai/bachcl/Raw_fastq/Legionella/Strain_comparison/{comparison_ID}" >&2
 	echo "   -o,--output    [path]          folder where the final output files will be written, by default :
                                                /srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/NGS_results/Strain_comparison/{comparison_ID}/{analyse_id}_Strain-Comparison" >&2
 	echo >&2
 	echo "   -t,--adapters  [True/False]    remove Illumina adaptaters, by default : True" >&2
 	echo "   -n,--anonymous [True/False]    anonymise the sample names in the output files, by default : False" >&2
 	echo "   -i,--intra     [True/False]    enables the analysis of intra-group SNPs, by default : True" >&2
 	echo "   -l,--cluster   [True/False]    enables cgMLST clustering analyses, by default : True" >&2
 	echo "   -z,--zoom      [str]           enable ReporTree zoom functionality on the samples analysed (analyse, by default), none, or sample(s) ID to zoom" >&2
 	echo "   -a,--meta      [path]          TSV file containing metadata for all the samples; must contain columns ID, ST, Year, Origin, Sequencing_ID and Comparison; by default :
                                                /srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/Input_analysis_nextflow/Strains_{comparison_ID}.txt" >&2
	echo >&2
 	echo "   -h, --help                     write this report and exit" >&2
    echo >&2
}

usage() {
    echo "Usage: $0 -d <comparison_id> [options]"
    echo ""
    echo "Options:"
    echo "  -d, --compare    Comparison ID (required)"
    echo ""
    echo "  -c, --config     Config file"
    echo "  -o, --output     Output folder"
    echo "  -m, --tmp        Temporary folder"
    echo "  -w, --work       Work folder"
    echo ""
    echo "  -t, --adapters   Remove Illumina adapters (True/False)"
    echo "  -n, --anonymous  Anonymised samples (True/False)"
    echo "  -i, --intra      intra-group SNPs (True/False)"
 	echo "  -l, --cluster    cgMLST clustering (True/False)"
    echo "  -z, --zoom       ReporTree zoom"
    echo "  -a, --meta       Metadata TSV file"
    echo ""
    echo "  -h, --help       Help"
}

################################################################################
# Configuration
## Variables init
analyse_id=""
comparison_id=""
config_file=""
output_folder_prefix=""
tmp_folder_prefix=""
work_folder_prefix=""
adapters=""
anonymous=""
intragroup=""
clustering=""
zoom=""
metadata_user=""

## Variables fixed
analyse_id=$(date +%Y%m%d)
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mail_sender=$(getent passwd "${USER}" | cut -d ':' -f 5)
mailing_list="christophe.ginevra@chu-lyon.fr,camille.jacqueline@chu-lyon.fr,aurelie.peticca@chu-lyon.fr"
# mailing_list="aurelie.peticca@chu-lyon.fr"


## Default values
config_file="${script_dir}/config/strain_comparison.config"

output_folder_prefix="/srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/NGS_results/Strain_comparison"
work_folder_prefix="/srv/scratch/iai/bachcl/result/Legionella/Strain_comparison"
tmp_folder_prefix="/srv/scratch/iai/bachcl/Raw_fastq/Legionella/Strain_comparison"
adapters="true"
anonymous="false"
intragroup="true"
clustering="true"
zoom="analyse"
metadata_user_prefix="/srv/net/cluqumngs/TMP_IAI/04_CNR_Legionella/Input_analysis_nextflow/Strains_"


# User values
## Check args presence
if [ $# -eq 0 ]; then
    echo "ERROR: --compare is required"
    usage
    echo ""
    exit 1
fi

## Parsing loop
while [ $# -gt 0 ]; do
    case "$1" in

        -d|--compare)
            comparison_id="${2:?ERROR: missing value for --compare}"
            shift 2
            ;;

        -c|--config)
            config_file="${2:?ERROR: missing value for --config}"
            shift 2
            ;;

        -o|--output)
            output_folder_prefix="${2:?ERROR: missing value for --output}"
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

        -t|--adapters)
            adapters="${2:?ERROR: missing value for --adapters}"
            shift 2
            ;;

        -n|--anonymous)
            anonymous="${2:?ERROR: missing value for --anonymous}"
            shift 2
            ;;

        -i|--intra)
            intragroup="${2:?ERROR: missing value for --intra}"
            shift 2
            ;;

        -l|--cluster)
            clustering="${2:?ERROR: missing value for --cluster}"
            shift 2
            ;;

        -a|--meta)
            metadata_user="${2:?ERROR: missing value for --meta}"
            shift 2
            ;;

        -z|--zoom)
            zoom="${2:?ERROR: missing value for --zoom}"

            if [[ "$zoom" =~ ^(none|analyse|[A-Za-z0-9-]{6,100})$ ]]; then
                :
            else
                echo "ERROR: invalid value for --zoom (allowed: analyse, none or sample ID list)" >&2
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

## Required argument check
if [[ -z "${comparison_id}" ]]; then
    echo "ERROR: --compare is required"
    usage
    echo ""
    exit 1
fi

## Generate folder names
output_folder="${output_folder_prefix}/${comparison_id}/${analyse_id}_Strain-Comparison"
tmp_folder="${tmp_folder_prefix}/${comparison_id}"
work_folder="${work_folder_prefix}/${comparison_id}/${analyse_id}_Strain-Comparison/work"
result_folder="${work_folder_prefix}/${comparison_id}/${analyse_id}_Strain-Comparison"


## Metadata
if [[ -z "${metadata_user}" ]]; then
    metadata_user="${metadata_user_prefix}${comparison_id}.txt"
fi

if [[ ! -f "${metadata_user}" ]]; then
    echo "ERROR: file not found: ${metadata_user}" >&2
    exit 1
fi

### Check if TSV
header=$(head -n1 "${metadata_user}")
[[ "${header}" == *$'\t'* ]] || {
    echo "ERROR: ${metadata_user} is not a TSV file." >&2
    exit 1
}

### Check mandatory columns
for col in ID ST Year Origin Comparison; do
    grep -qw "${col}" <<< "$(tr '\t' '\n' <<< "${header}")" || {
        echo "ERROR: Missing column '${col}' in ${metadata_user}" >&2
        exit 1
    }
done


################################################################################
# Start script
## Variables for launching Nextflow
pipeline_file="${script_dir}/workflow_strain_comparison.nf"
nf_exec="${script_dir}/../nextflow_25.10.4"
nextflow_error_log="${result_folder}/LOGS/nextflow_${comparison_id}_${analyse_id}.log"

echo "START -----------------------------------------------------------------------------------------------------------------"
echo ""

## Start SNP and cgMLST Comparison
echo "--- STRAIN COMPARISON ANALYSIS STARTING -------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

### Notification
mail_body=$(cat <<EOF
Bonjour,

Ceci est un message automatique généré par le pipeline Strain-Comparison.
Merci de ne pas répondre à cet e-mail.

L'analyse Strain-Comparison nommée ${comparison_id} vient de débuter.

Informations sur l'analyse
- Pipeline : Strain-Comparison
- Organisme : Legionella
- Comparaison : ${comparison_id}
- Metadata : ${metadata_user}
- Statut : En cours
- Date de lancement : $(date '+%d/%m/%Y %H:%M:%S')
- Serveur : $(hostname)
- Utilisateur ayant lancé l'analyse : ${mail_sender}

Une fois l'analyse terminée, les résultats seront disponibles dans le dossier suivant :
${output_folder}

Un nouvel e-mail sera envoyé à la fin de l'analyse.

Cordialement,
Le pipeline Strain-Comparison
EOF
)
echo -e "${mail_body}" \
    | mail -a "Content-Type: text/plain; charset=UTF-8" \
        -s "DEBUT : Strain-Comparison ${comparison_id} (email automatique)" ${mailing_list}


if ! k5start -U -f /home/chu-lyon.fr/ginevrach/login.kt \
    -- "${nf_exec}" \
    -C "${config_file}" \
    run "${pipeline_file}" \
    --suffix "${comparison_id}" \
    --input "${tmp_folder}" \
    -w "${work_folder}" \
    -profile local \
    --result "${result_folder}" \
    --adapters "${adapters}" \
    --anonymous "${anonymous}" \
    --intra_snippy "${intragroup}" \
    --clustering "${clustering}" \
    --rep_zoom "${zoom}" \
    --metadata "${metadata_user}" \
    -with-trace "${result_folder}/LOGS/nextflow_${comparison_id}_${analyse_id}.txt" \
    -with-report "${result_folder}/LOGS/nextflow_${comparison_id}_${analyse_id}.html" \
    2>&1 | tee "${nextflow_error_log}"
then
    nextflow_status=0
else
    nextflow_status=${PIPESTATUS[0]}
fi

### Notification
if [[ "${nextflow_status}" -ne 0 ]]; then

    echo "ERROR: Strain-Comparison analysis has failed (exit code: ${nextflow_status})" >&2
    mail_body=$(cat <<EOF
Bonjour,

Ceci est un message automatique généré par le pipeline Strain-Comparison.
Merci de ne pas répondre à cet e-mail.

L'analyse Strain-Comparison nommée ${comparison_id} a échoué.

Informations sur l'analyse :
- Pipeline : Strain-Comparison
- Organisme : Legionella
- Comparaison : ${comparison_id}
- Metadata : ${metadata_user}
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
Le pipeline Strain-Comparison


----------------------------------------------------------------------
100 dernières lignes de sortie Nextflow :
----------------------------------------------------------------------


$(tail -n 100 "${nextflow_error_log}")

EOF
)

    echo -e "${mail_body}" \
        | mail -a "Content-Type: text/plain; charset=UTF-8" \
            -s "ECHEC : Strain-Comparison ${comparison_id} (email automatique)" \
            ${mailing_list}

    exit "${nextflow_status}"
fi

chmod -R 777 "${result_folder}" 2>/dev/null

echo "--- FINISHED ----------------------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

# Copy results from calculation engine to storage server
echo "--- SAVING OUTPUT DATA -----------------------------------------------------------------------------------------------"
echo "Start: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

## Synchronising every files/folders, dev and work not needed
mkdir -p "${output_folder}"
rsync -avQ \
    --exclude='dev' \
    --exclude='work' \
    "${result_folder}/" "${output_folder}/"
echo ""
chmod -R 777 "${output_folder}" 2>/dev/null

echo "--- FINISHED ----------------------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""


## Remove results from calculation engine
echo "Deleting... ${work_folder}"
rm -fr "${work_folder}"
rm -fr "${result_folder}/dev/0-1_Trimmed"            # Warning: Delete Trimmed Reads for space
rm -f "${result_folder}"/dev/1_Snippy-*/*/*/*.bam*  # Warning: Delete Bam files for space
echo "Deleting... ${tmp_folder}"
rm -fr "${tmp_folder}"

echo "--- FINISHED - to DELETE ----------------------------------------------------------------------------------------------"
echo "End: $(date '+%d/%m/%Y %H:%M:%S')"
echo ""

### Notification
mail_body=$(cat <<EOF
Bonjour,

Ceci est un message automatique généré par le pipeline Strain-Comparison.
Merci de ne pas répondre à cet e-mail.

L'analyse Strain-Comparison nommée ${comparison_id} est terminée.

Informations sur l'analyse
- Pipeline : Strain-Comparison
- Organisme : Legionella
- Comparaison : ${comparison_id}
- Metadata : ${metadata_user}
- Statut : Terminé
- Date de fin : $(date '+%d/%m/%Y %H:%M:%S')
- Serveur : $(hostname)
- Utilisateur ayant lancé l'analyse : ${mail_sender}

Les résultats de l'analyse sont désormais disponibles dans le dossier suivant :
${output_folder}

Cordialement,
Le pipeline Strain-Comparison
EOF
)
echo -e "${mail_body}" \
    | mail -a "Content-Type: text/plain; charset=UTF-8" \
        -s "FIN : Strain-Comparison ${comparison_id} (email automatique)" ${mailing_list}

echo "END -------------------------------------------------------------------------------------------------------------------"
