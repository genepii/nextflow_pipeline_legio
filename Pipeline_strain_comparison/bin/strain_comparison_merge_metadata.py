#!/usr/bin/env python3

"""
Merge previous, NCBI and new metadata files.

Processing:
    - Merge metadata files using the ID column (first column).
    - Apply the following priority for duplicate IDs:
        1. old-meta
        2. ncbi-meta
        3. new-meta
    - Apply priority independently to each metadata column.
    - Keep all columns except:
        Seq_ID, Analyse_ID, READS_1, READS_2 and FASTA.
    - Replace empty and null values with NA.
    - Ensure that each ID appears only once in the output.
    - Preserve the original column order, adding new columns
      encountered in subsequent files.
    - Ignore NCBI metadata files that are missing, empty
      or contain no valid IDs.
"""

import argparse
import csv
import os
import sys
from collections import OrderedDict


# Columns to exclude from the output
EXCLUDED_COLUMNS = {
    "Seq_ID",
    "Analyse_ID",
    "READS_1",
    "READS_2",
    "FASTA",
}

# Values considered missing
NULL_VALUES = {
    "",
    "none",
    "null",
    "nan",
    "na",
}


def normalize_value(value):
    """Replace empty and null-like values with NA."""

    if value is None:
        return "NA"

    value = value.strip()

    if value.lower() in NULL_VALUES:
        return "NA"

    return value


def read_metadata(filepath):
    """
    Read a TSV metadata file.

    Returns:
        - List of retained column names.
        - Ordered dictionary containing metadata indexed by ID.
    """

    metadata = OrderedDict()

    with open(filepath, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if not reader.fieldnames:
            return [], metadata

        if reader.fieldnames[0] != "ID":
            raise ValueError(
                f"The first column must be named 'ID' in {filepath}"
            )

        columns = [
            column
            for column in reader.fieldnames
            if column not in EXCLUDED_COLUMNS
        ]

        for row in reader:
            sample_id = normalize_value(row.get("ID"))

            # Skip rows without a valid ID
            if sample_id == "NA":
                continue

            values = {
                column: normalize_value(row.get(column))
                for column in columns
            }

            if sample_id not in metadata:
                metadata[sample_id] = values

            else:
                # Keep the first non-missing value within the same file
                for column in columns:
                    if (
                        metadata[sample_id][column] == "NA"
                        and values[column] != "NA"
                    ):
                        metadata[sample_id][column] = values[column]

    return columns, metadata


def merge_metadata(files):
    """
    Merge metadata files according to their priority.

    Files must be provided in priority order:
        old-meta > ncbi-meta > new-meta.

    Missing, empty or invalid NCBI files without valid IDs are ignored.
    Existing non-missing values are never overwritten.
    """

    merged = OrderedDict()
    all_columns = ["ID"]

    for filepath in files:

        if filepath is None or not filepath.strip():
            continue

        is_ncbi = "ncbi" in os.path.basename(filepath).lower()

        # Handle missing input files
        if not os.path.isfile(filepath):
            if is_ncbi:
                print(
                    f"WARNING: NCBI metadata file not found, skipping: {filepath}",
                    file=sys.stderr,
                )
                continue

            raise FileNotFoundError(
                f"Metadata file not found: {filepath}"
            )

        columns, metadata = read_metadata(filepath)

        # Ignore empty NCBI files or files without valid IDs
        if is_ncbi and not metadata:
            print(
                f"WARNING: NCBI metadata file is empty or contains no valid IDs, "
                f"skipping: {filepath}",
                file=sys.stderr,
            )
            continue

        # Empty non-NCBI files are invalid
        if not columns and not metadata:
            raise ValueError(f"Empty metadata file: {filepath}")

        # Add new columns while preserving their original order
        for column in columns:
            if column not in all_columns:
                all_columns.append(column)

        for sample_id, values in metadata.items():

            if sample_id not in merged:
                merged[sample_id] = {
                    column: "NA"
                    for column in all_columns
                    if column != "ID"
                }

            # Add newly encountered columns to existing records
            for column in all_columns:
                if column != "ID" and column not in merged[sample_id]:
                    merged[sample_id][column] = "NA"

            # Fill missing values without overwriting higher-priority data
            for column, value in values.items():

                if column not in merged[sample_id]:
                    merged[sample_id][column] = "NA"

                if (
                    merged[sample_id][column] == "NA"
                    and value != "NA"
                ):
                    merged[sample_id][column] = value

    return all_columns, merged


def write_metadata(filepath, columns, metadata):
    """Write the merged metadata as a TSV file."""

    with open(filepath, "w", encoding="utf-8", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n",
        )

        writer.writeheader()

        for sample_id, values in metadata.items():
            row = {"ID": sample_id}
            row.update(values)
            writer.writerow(row)


def main():

    parser = argparse.ArgumentParser(
        description="Merge previous, NCBI and new metadata files."
    )

    parser.add_argument(
        "--old-meta",
        default=None,
        help="Previous metadata TSV file.",
    )

    parser.add_argument(
        "--ncbi-meta",
        default=None,
        help="NCBI metadata TSV file (optional).",
    )

    parser.add_argument(
        "--new-meta",
        default=None,
        help="New metadata TSV file.",
    )

    parser.add_argument(
        "--out-meta",
        required=True,
        help="Output merged metadata TSV file.",
    )

    args = parser.parse_args()

    files = [
        args.old_meta,
        args.ncbi_meta,
        args.new_meta,
    ]

    if not any(files):
        parser.error("At least one input metadata file is required.")

    try:
        columns, merged = merge_metadata(files)

        write_metadata(
            args.out_meta,
            columns,
            merged,
        )

    except (OSError, ValueError, csv.Error) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
