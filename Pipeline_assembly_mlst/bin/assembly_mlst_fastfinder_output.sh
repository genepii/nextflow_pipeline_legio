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
# Column 2 corresponds to ST.
# Apply specific replacements exclusively to this column.
awk -F '\t' -v OFS='\t' '

    NR == 1 {
        # Replace ST values exclusively in column 2
        if ($2 == "Novel ST*") {
            $2 = "Novel"
        }
        else if ($2 == "Novel ST") {
            $2 = "Unassigned"
        }
        else if ($2 == "MA?") {
            $2 = "Heterogeneous"
        }
        else if ($2 == "?") {
            $2 = "Ambiguous"
        }
        else if ($2 == "MD-") {
            $2 = "Incomplete"
        }
        else if ($2 == "-") {
            $2 = "Missing"
        }
        else if ($2 == "NAT") {
            $2 = "Unmatched"
        }

        print
    }

' "$INPUT" \
    | sed 's/\t/,/g' \
    | sed 's/,,/,Nvx,/g' \
    | sed 's/,0,/,FAILED,/g' \
    | sed 's/,999,/,Nvx,/g' \
    > "$OUTPUT"

# -------------------------
# Replace sample ID and add parameters
# -------------------------

# Replace the first field with the sample ID and append parameters
# when provided.
TEMP_OUTPUT="${OUTPUT}.tmp"

awk -F',' -v OFS=',' \
    -v sample="$SAMPLE" \
    -v params="$PARAMS" '
    {
        $1 = sample

        if (params != "") {
            n = split(params, values, ",")
            for (i = 1; i <= n; i++) {
                $(NF + 1) = values[i]
            }
        }

        print
    }
' "$OUTPUT" > "$TEMP_OUTPUT"

mv "$TEMP_OUTPUT" "$OUTPUT"

# -------------------------
# Completion message
# -------------------------

echo "Output generated: $OUTPUT"
