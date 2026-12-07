#!/usr/bin/env python3

"""
Extract selected cgMLST loci from a chewBBACA summary table and optionally
append relevant profiles from an NCBI summary table.

- Validate input files and command-line arguments.
- Read the list of requested cgMLST loci.
- Extract samples belonging to the requested comparison from metadata.
- Extract the requested cgMLST loci from the chewBBACA summary.
- Convert missing allele values to 0.
- Log samples from the comparison that are missing from the chewBBACA summary.
- Optionally append relevant profiles from an NCBI summary.
- Match the first NCBI column to the output sample identifier regardless of its header name.
- Match subsequent NCBI columns by header name.
- Ignore NCBI rows without a sample identifier or without relevant allele data.
- Optionally log loci containing missing alleles (but not only ones) and the affected samples.
- Keep the last occurrence of duplicate Sample_IDs in the final output.
- Validate and write the final output TSV.
- Generate missing-sample, missing-allele, and error logs.

Arguments:
    1  - SUMMARY
         chewBBACA summary table

    2  - NCBI_SUMMARY
         NCBI summary table, or none/None to disable NCBI processing

    3  - METADATA
         Metadata TSV containing a "Comparison" column

    4  - GENES
         File containing one cgMLST locus per line

    5  - COMPARISON
         Comparison value used to identify the relevant samples

    6  - OUTPUT
         Output TSV file

    7  - MISSING_LOG
         File containing samples from the comparison that are missing
         from SUMMARY

    8  - REMOVAL_LOG
         File containing loci with missing alleles and the samples
         responsible for the missing alleles

    9  - ERROR_FILE
         Error flag file

    10 - HEADER_FIRST
         Name of the first column in the output

    11 - REMOVE
         "true" or "false".
         Columns containing 0 are logged in REMOVAL_LOG.
"""


import csv
import sys
from pathlib import Path


def die(message):
    """Print an error message and exit."""
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(1)


def read_tsv(path):
    """Read a TSV file and return rows as lists."""
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle, delimiter="\t"))


def write_tsv(path, rows):
    """Write rows to a TSV file."""
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerows(rows)


def append_line(path, line):
    """Append one line to a file."""
    with open(path, "a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def validate_output(path):
    """
    Validate the generated output file.

    The output must:
        - exist,
        - not be empty,
        - contain at least two columns.
    """
    if not path.is_file():
        die(f"Output file was not generated: {path}")

    if path.stat().st_size == 0:
        error_file.write_text("1", encoding="utf-8")
        sys.exit(0)

    with open(path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")

        try:
            header = next(reader)
        except StopIteration:
            error_file.write_text("1", encoding="utf-8")
            sys.exit(0)

        if len(header) < 2:
            error_file.write_text("1", encoding="utf-8")
            sys.exit(0)


def main():
    if len(sys.argv) != 12:
        die(
            "Expected 11 arguments, got "
            f"{len(sys.argv) - 1}.\n"
            "Usage: "
            f"{sys.argv[0]} SUMMARY NCBI_SUMMARY METADATA GENES "
            "COMPARISON OUTPUT MISSING_LOG REMOVAL_LOG ERROR_FILE "
            "HEADER_FIRST REMOVE"
        )

    summary_file = Path(sys.argv[1])
    ncbi_summary_file = sys.argv[2]
    metadata_file = Path(sys.argv[3])
    genes_file = Path(sys.argv[4])
    comparison = sys.argv[5]
    output_file = Path(sys.argv[6])
    missing_log_file = Path(sys.argv[7])
    removal_log_file = Path(sys.argv[8])
    error_file = Path(sys.argv[9])
    header_first = sys.argv[10]
    remove = sys.argv[11].lower()

    # -------------------------------------------------------------------------
    # Validate arguments
    # -------------------------------------------------------------------------

    for path in (summary_file, metadata_file, genes_file):
        if not path.is_file():
            die(f"File not found: {path}")

    if ncbi_summary_file.lower() != "none":
        ncbi_path = Path(ncbi_summary_file)

        if not ncbi_path.is_file():
            die(
                "NCBI_SUMMARY must be 'none', 'None' or an existing file: "
                f"{ncbi_summary_file}"
            )
    else:
        ncbi_path = None

    if not header_first:
        die("HEADER_FIRST cannot be empty.")

    if remove not in {"true", "false"}:
        die("REMOVE must be 'true' or 'false'.")

    remove_columns = remove == "true"

    # -------------------------------------------------------------------------
    # Initialize log files
    # -------------------------------------------------------------------------

    missing_log_file.write_text("", encoding="utf-8")
    removal_log_file.write_text("", encoding="utf-8")
    error_file.write_text("", encoding="utf-8")

    # -------------------------------------------------------------------------
    # Read requested genes
    # -------------------------------------------------------------------------

    genes = set()

    with open(genes_file, "r", encoding="utf-8") as handle:
        for line in handle:
            gene = line.strip()

            if gene:
                genes.add(gene)

    # -------------------------------------------------------------------------
    # Read metadata and extract samples belonging to the comparison
    # -------------------------------------------------------------------------

    metadata_rows = read_tsv(metadata_file)

    if not metadata_rows:
        die("Metadata file is empty.")

    metadata_header = metadata_rows[0]

    try:
        comparison_col = metadata_header.index("Comparison")
    except ValueError:
        die('Column "Comparison" not found in metadata.')

    metadata_samples = set()

    for row in metadata_rows[1:]:
        if not row:
            continue

        if len(row) <= comparison_col:
            continue

        if row[comparison_col] == comparison:
            metadata_samples.add(row[0])

    # -------------------------------------------------------------------------
    # Read chewBBACA summary
    # -------------------------------------------------------------------------

    summary_rows = read_tsv(summary_file)

    if not summary_rows:
        die("SUMMARY file is empty.")

    summary_header = summary_rows[0]

    # First column is always the sample identifier.
    keep_indices = [0]

    # Keep only requested cgMLST loci.
    for index, column_name in enumerate(summary_header[1:], start=1):
        if column_name in genes:
            keep_indices.append(index)

    if len(keep_indices) == 1:
        error_file.write_text("1", encoding="utf-8")
        sys.exit(0)

    # -------------------------------------------------------------------------
    # Build output header
    # -------------------------------------------------------------------------

    output_header = []

    for index in keep_indices:
        if index == 0:
            output_header.append(header_first)
        else:
            output_header.append(summary_header[index])

    output_rows = [output_header]

    # -------------------------------------------------------------------------
    # Extract only samples belonging to the requested comparison
    # -------------------------------------------------------------------------

    found_samples = set()

    for row in summary_rows[1:]:
        if not row:
            continue

        sample_id = row[0]

        # Ignore samples that do not belong to the requested comparison.
        if sample_id not in metadata_samples:
            continue

        found_samples.add(sample_id)

        selected_row = []

        for index in keep_indices:
            value = row[index] if index < len(row) else ""

            # Empty values are represented as missing alleles.
            if value == "":
                value = "0"

            selected_row.append(value)

        output_rows.append(selected_row)

    # -------------------------------------------------------------------------
    # Write samples from metadata that are missing from SUMMARY
    #
    # Format:
    # comparison    SAMPLE MISSING FROM PREVIOUS    sample_id
    # -------------------------------------------------------------------------

    missing_samples = sorted(metadata_samples - found_samples)

    for sample_id in missing_samples:
        append_line(
            missing_log_file,
            f"{comparison}\tSAMPLE MISSING FROM PREVIOUS\t{sample_id}",
        )

    # -------------------------------------------------------------------------
    # Write if no sample from the comparison has an allelic profile
    #
    # Format:
    # comparison    NO ALLELIC PROFILE    NA
    # -------------------------------------------------------------------------

    if not found_samples:
        append_line(
            missing_log_file,
            f"{comparison}\tNO ALLELIC PROFILE\tNA",
        )

    # -------------------------------------------------------------------------
    # Append relevant NCBI profiles
    # -------------------------------------------------------------------------

    if ncbi_path is not None:
        ncbi_rows = read_tsv(ncbi_path)

        if ncbi_rows:
            ncbi_header = ncbi_rows[0]

            # The first NCBI column ALWAYS corresponds to the first
            # output column, regardless of its header name.
            matching_columns = {0: 0}

            # Match all subsequent columns by header name.
            ncbi_columns = {}

            for index, column_name in enumerate(
                ncbi_header[1:],
                start=1,
            ):
                if column_name not in ncbi_columns:
                    ncbi_columns[column_name] = index

            for output_index in range(1, len(output_header)):
                column_name = output_header[output_index]

                matching_columns[output_index] = ncbi_columns.get(
                    column_name
                )

            # Process NCBI rows.
            for row in ncbi_rows[1:]:
                if not row:
                    continue

                # The first NCBI column is the sample identifier.
                sample_id = row[0] if len(row) > 0 else ""

                # Ignore rows without a sample identifier.
                if not sample_id:
                    continue

                output_row = []

                # Track whether at least one relevant NCBI column
                # contains an actual value.
                has_relevant_value = False

                for output_index in range(len(output_header)):
                    ncbi_index = matching_columns[output_index]

                    if ncbi_index is None:
                        value = ""
                    elif ncbi_index >= len(row):
                        value = ""
                    else:
                        value = row[ncbi_index]

                    if value != "":
                        has_relevant_value = True

                    if value == "":
                        value = "0"

                    output_row.append(value)

                # Ignore rows where no relevant output column had a value.
                #
                # The first column is the sample identifier and is therefore
                # not considered when deciding whether the row has a profile.
                relevant_values = output_row[1:]

                if not any(value != "0" for value in relevant_values):
                    continue

                output_rows.append(output_row)

    # -------------------------------------------------------------------------
    # Log missing alleles
    #
    # Format:
    # MISSING_ALLELE    gene_name    sample1,sample2
    # -------------------------------------------------------------------------

    if remove_columns and len(output_rows) > 1:
        columns_to_remove = set()

        for column_index in range(1, len(output_header)):
            zero_samples = []
            non_zero_found = False

            for row in output_rows[1:]:
                if column_index >= len(row):
                    continue

                value = row[column_index]

                if value == "0":
                    zero_samples.append(row[0])
                elif value != "":
                    non_zero_found = True

            # only columns containing both missing and non-missing alleles
            if zero_samples and non_zero_found:
                columns_to_remove.add(column_index)

                append_line(
                    removal_log_file,
                    f"MISSING_ALLELE\t"
                    f"{output_header[column_index]}\t"
                    f"{','.join(zero_samples)}",
                )

            # # Remove the identified columns.
            # if columns_to_remove:
            #     keep_after_removal = [
            #       index
            #       for index in range(len(output_header))
            #            if index not in columns_to_remove
            #           ]
            #     output_rows = [
            #         [row[index] for index in keep_after_removal]
            #             for row in output_rows
            #         ]

    # -------------------------------------------------------------------------
    # Remove duplicate Sample_ID rows
    #
    # Keep only the last occurrence of each Sample_ID.
    # The header is always preserved.
    # -------------------------------------------------------------------------

    if len(output_rows) > 1:
        header = output_rows[0]
        rows_by_sample = {}

        for row in output_rows[1:]:
            sample_id = row[0]
            rows_by_sample[sample_id] = row

        output_rows = [header] + list(rows_by_sample.values())

    # -------------------------------------------------------------------------
    # Write final output
    # -------------------------------------------------------------------------

    write_tsv(output_file, output_rows)

    # -------------------------------------------------------------------------
    # Validate final output
    # -------------------------------------------------------------------------

    validate_output(output_file)

    # -------------------------------------------------------------------------
    # Final status
    # -------------------------------------------------------------------------

    print(f"Output generated: {output_file}")

    if ncbi_path is None:
        print("NCBI summary: disabled")
    else:
        print(f"NCBI summary appended: {ncbi_summary_file}")

    print(f"Missing alleles: {str(remove_columns).lower()}")
    print("Output validation: OK")


if __name__ == "__main__":
    main()
