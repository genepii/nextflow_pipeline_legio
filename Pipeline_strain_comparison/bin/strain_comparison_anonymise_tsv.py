#!/usr/bin/env python3

"""
Anonymize sample identifiers in a cgMLST matrix and associated files.

Inputs:
    - ChewBBACA cgMLST allele matrix.
    - Optional nomenclature file.
    - Optional metadata file.

Outputs:
    - Anonymized cgMLST matrix.
    - Optional anonymized nomenclature file.
    - Optional anonymized metadata file.
    - TSV log mapping anonymized IDs to previous IDs.

The same ID mapping is applied to all input files.
"""

import argparse
import sys

import pandas as pd

from strain_comparison_anonymise_id import anonymise_ids


def parse_arguments():
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description="Anonymize sample IDs in cgMLST and associated files."
    )

    parser.add_argument(
        "--cgmlst",
        required=True,
        help="Input cgMLST TSV matrix."
    )

    parser.add_argument(
        "--nomenclature",
        default=None,
        help="Optional input nomenclature TSV file."
    )

    parser.add_argument(
        "--metadata",
        default=None,
        help="Optional input metadata TSV file."
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output anonymized cgMLST matrix."
    )

    parser.add_argument(
        "--output-nom",
        default=None,
        help="Output anonymized nomenclature TSV file."
    )

    parser.add_argument(
        "--output-meta",
        default=None,
        help="Output anonymized metadata TSV file."
    )

    parser.add_argument(
        "--log",
        required=True,
        help="Output TSV file recording anonymized IDs."
    )

    return parser.parse_args()


def read_tsv(input_file):
    """Read a TSV file while preserving values as strings."""

    return pd.read_csv(
        input_file,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )


def write_tsv(df, output_file):
    """Write a dataframe as a TSV file."""

    df.to_csv(
        output_file,
        sep="\t",
        index=False
    )


def anonymize_cgmlst(input_file, output_file):
    """
    Anonymize the first column of the cgMLST matrix.

    Returns:
        dict: Mapping between original and anonymized IDs.
    """

    df = read_tsv(input_file)

    if len(df.columns) == 0:
        raise ValueError(
            "The input cgMLST matrix is empty or invalid."
        )

    # Identify the first column.
    id_column = df.columns[0]

    # Store original identifiers.
    previous_ids = df[id_column].copy()

    # Generate anonymized identifiers.
    anonymized_ids = anonymise_ids(previous_ids)

    # Replace original identifiers.
    df[id_column] = anonymized_ids

    # Save anonymized matrix.
    write_tsv(df, output_file)

    # Build original-to-anonymized mapping.
    return dict(zip(previous_ids, anonymized_ids))


def update_identifiers(
    input_file,
    output_file,
    id_column,
    id_mapping
):
    """
    Anonymize identifiers in an associated TSV file.

    All other columns are preserved.
    Identifiers absent from the mapping remain unchanged.
    """

    df = read_tsv(input_file)

    if id_column not in df.columns:
        raise ValueError(
            f"Column '{id_column}' not found in {input_file}."
        )

    # Replace identifiers using the cgMLST mapping.
    df[id_column] = df[id_column].map(
        lambda sample_id: id_mapping.get(
            sample_id,
            sample_id
        )
    )

    # Save updated file.
    write_tsv(df, output_file)


def write_mapping_log(id_mapping, output_file):
    """Write the anonymization mapping log."""

    log_df = pd.DataFrame({
        "ID": list(id_mapping.values()),
        "ID_PREVIOUS": list(id_mapping.keys())
    })

    # Keep only identifiers that were actually modified.
    log_df = log_df[
        log_df["ID"] != log_df["ID_PREVIOUS"]
    ]

    write_tsv(log_df, output_file)


def main():
    """Run the anonymization workflow."""

    args = parse_arguments()

    try:
        # Validate optional input/output pairs.
        if bool(args.nomenclature) != bool(args.output_nom):
            raise ValueError(
                "--nomenclature and --output-nom must be provided together."
            )

        if bool(args.metadata) != bool(args.output_meta):
            raise ValueError(
                "--metadata and --output-meta must be provided together."
            )

        # Anonymize the cgMLST matrix.
        id_mapping = anonymize_cgmlst(
            input_file=args.cgmlst,
            output_file=args.output
        )

        # Update nomenclature if provided.
        if args.nomenclature:
            update_identifiers(
                input_file=args.nomenclature,
                output_file=args.output_nom,
                id_column="sequence",
                id_mapping=id_mapping
            )

        # Update metadata if provided.
        if args.metadata:
            update_identifiers(
                input_file=args.metadata,
                output_file=args.output_meta,
                id_column="ID",
                id_mapping=id_mapping
            )

        # Write anonymization mapping log.
        write_mapping_log(
            id_mapping=id_mapping,
            output_file=args.log
        )

    except Exception as error:
        print(
            f"ERROR: {error}",
            file=sys.stderr
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
