#!/usr/bin/env bash

set -euo pipefail

# -------------------------
# Usage
# -------------------------
usage() {
    echo "Usage: $0 --input <input.tsv> --sample <sample_id> --params <fastfinder_value> --output <output.csv>" >&2
    exit 1
}

# -------------------------
# Initialize arguments
# -------------------------
INPUT=""
SAMPLE=""
PARAMS=""
OUTPUT=""

# -------------------------
# Parse arguments
# -------------------------
while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)
            INPUT="$2"
            shift 2
            ;;
        --sample)
            SAMPLE="$2"
            shift 2
            ;;
        --params)
            PARAMS="$2"
            shift 2
            ;;
        --output)
            OUTPUT="$2"
            shift 2
            ;;
        -h|--help)
            usage
            ;;
        *)
            echo "Unknown argument: $1" >&2
            usage
            ;;
    esac
done

# -------------------------
# Validate required arguments
# -------------------------

if [[ -z "$INPUT" || -z "$SAMPLE" || -z "$OUTPUT" ]]; then
    usage
fi

# Check input file existence
if [[ ! -f "$INPUT" ]]; then
    echo "Error: Input file not found: $INPUT" >&2
    exit 1
fi

# -------------------------
# Prepare sample replacement
# -------------------------

# Escape special characters used in sed replacement strings
escape_sed_replacement() {
    printf '%s' "$1" | sed 's/[&|\\]/\\&/g'
}

SAMPLE_ESCAPED=$(escape_sed_replacement "$SAMPLE")
PARAMS_ESCAPED=$(escape_sed_replacement "$PARAMS")

# Build the sample replacement string
if [[ -n "$PARAMS" ]]; then
    SAMPLE_REPLACEMENT="${SAMPLE_ESCAPED},${PARAMS_ESCAPED}"
else
    SAMPLE_REPLACEMENT="$SAMPLE_ESCAPED"
fi

# -------------------------
# Process input TSV
# -------------------------

# The input contains a single data row without headers.
# Apply specific replacements to all columns except column 1.
awk -F '\t' -v OFS='\t' '

    NR == 1 {
        for (i = 2; i <= NF; i++) {

            if ($i == "Novel ST*") {
                $i = "Novel"
            }
            else if ($i == "Novel ST") {
                $i = "Unassigned"
            }
            else if ($i == "MA?") {
                $i = "Heterogeneous"
            }
            else if ($i == "?") {
                $i = "Ambiguous"
            }
            else if ($i == "MD-") {
                $i = "Incomplete"
            }
            else if ($i == "-") {
                $i = "Missing"
            }
            else if ($i == "NAT") {
                $i = "Unmatched"
            }
        }

        print
    }

' "$INPUT" \
    | sed 's/\t/,/g' \
    | awk -F',' -v OFS=',' '
    {
        # Replace values in all columns except column 1
        for (i = 2; i <= NF; i++) {

            if ($i == "") {
                $i = "Nvx"
            }
            else if ($i == "0") {
                $i = "FAILED"
            }
            else if ($i == "999") {
                $i = "Nvx"
            }
        }

        print
    }
    ' > "$OUTPUT"

# -------------------------
# Replace sample ID and add parameters
# -------------------------

TEMP_OUTPUT="${OUTPUT}.tmp"

awk -F',' -v OFS=',' \
    -v sample="$SAMPLE" \
    -v params="$PARAMS" '
    {
        if (params != "") {
            $1 = sample OFS params
        } else {
            $1 = sample
        }

        print
    }
' "$OUTPUT" > "$TEMP_OUTPUT"

mv "$TEMP_OUTPUT" "$OUTPUT"

# -------------------------
# Completion message
# -------------------------

echo "Output generated: $OUTPUT"
