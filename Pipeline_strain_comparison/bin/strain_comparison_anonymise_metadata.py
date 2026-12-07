#!/usr/bin/env python3

"""
Anonymize sample IDs in two metadata tables.

Outputs:
- Anonymized standard metadata table
- Anonymized tracking metadata table
"""

import argparse

import pandas as pd

from strain_comparison_anonymise_id import anonymise_ids


def parse_arguments():
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description="Anonymize IDs in standard and tracking metadata tables."
    )

    parser.add_argument(
        "--metadata",
        required=True,
        help="Input standard metadata TSV file."
    )

    parser.add_argument(
        "--tracking",
        required=True,
        help="Input tracking metadata TSV file."
    )

    parser.add_argument(
        "--metadata-out",
        required=True,
        help="Output anonymized standard metadata TSV file."
    )

    parser.add_argument(
        "--tracking-out",
        required=True,
        help="Output anonymized tracking metadata TSV file."
    )

    return parser.parse_args()


def main():
    """Generate anonymized standard and tracking metadata files."""

    args = parse_arguments()

    # Load both metadata tables as strings to preserve leading zeros.
    metadata = pd.read_csv(
        args.metadata,
        sep="\t",
        dtype=str
    ).fillna("NA")

    tracking = pd.read_csv(
        args.tracking,
        sep="\t",
        dtype=str
    ).fillna("NA")

    # Validate the presence of the ID column.
    for name, dataframe in [
        ("metadata", metadata),
        ("tracking", tracking)
    ]:
        if "ID" not in dataframe.columns:
            raise ValueError(
                f"The {name} TSV file must contain an 'ID' column."
            )

    # Anonymize IDs using the shared function.
    metadata_anonymous = anonymise_ids(metadata["ID"])
    tracking_anonymous = anonymise_ids(tracking["ID"])

    # Generate anonymized standard metadata.
    metadata_output = metadata.copy()
    metadata_output["ID"] = metadata_anonymous

    metadata_output.to_csv(
        args.metadata_out,
        sep="\t",
        index=False
    )

    # Generate anonymized tracking metadata.
    tracking_output = tracking.copy()

    tracking_output.rename(
        columns={"ID": "ID_PREVIOUS"},
        inplace=True
    )

    tracking_output.insert(
        0,
        "ID",
        tracking_anonymous
    )

    tracking_output.to_csv(
        args.tracking_out,
        sep="\t",
        index=False
    )


if __name__ == "__main__":
    main()
