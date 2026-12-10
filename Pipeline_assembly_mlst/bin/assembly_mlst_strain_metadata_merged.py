#!/usr/bin/env python3

"""
Merge user metadata, Elgato metadata and extracted MLST alleles.

Processing:
    - Filter user metadata using the requested sample IDs.
    - Remove duplicate user IDs, keeping the last occurrence.
    - For Lp, merge Elgato Sample_ID and ST with user metadata.
    - For Lp, merge extracted MLST alleles using Sample_ID.
    - For other strains, use user metadata only.
    - Ensure that output contains only requested sample IDs.
    - Ensure that output IDs are unique.
    - Ensure that ID is the first column and ST the second.
"""

import argparse

import pandas as pd


def read_tsv(filepath):
    """Read a TSV file while preserving values as strings."""
    return pd.read_csv(
        filepath,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )


def validate_columns(df, required_columns, filepath):
    """Check that all required columns are present."""
    missing = set(required_columns) - set(df.columns)

    if missing:
        raise ValueError(
            f"Missing columns in {filepath}: {', '.join(sorted(missing))}"
        )


def validate_unique_ids(df, filepath):
    """Ensure that sample IDs are unique."""
    duplicated = df.loc[df["ID"].duplicated(), "ID"].unique().tolist()

    if duplicated:
        raise ValueError(
            f"Duplicate IDs found in {filepath}: {', '.join(duplicated)}"
        )


def parse_samples(samples):
    """Parse sample IDs supplied as separate or comma-separated values."""
    parsed_samples = []

    for value in samples:
        parsed_samples.extend(
            sample.strip()
            for sample in value.split(",")
            if sample.strip()
        )

    if not parsed_samples:
        raise ValueError("No sample IDs were provided.")

    return list(dict.fromkeys(parsed_samples))


def merge_metadata(strain, meta_user, meta_elgato, samples, genes):
    """Build the final metadata table."""

    # Read and filter user metadata.
    user = read_tsv(meta_user)
    validate_columns(user, ["ID"], meta_user)

    user = user[user["ID"].isin(samples)].copy()

    # Remove duplicate user IDs, keeping the last occurrence.
    user = user.drop_duplicates(
        subset="ID",
        keep="last",
    )

    # Remove existing ST to avoid column conflicts.
    user = user.drop(columns=["ST"], errors="ignore")

    metadata = user.copy()

    # Merge Elgato metadata and MLST alleles only for Lp.
    if strain == "Lp":

        if meta_elgato is None:
            raise ValueError(
                "--meta-elgato is required when --strain is Lp."
            )

        # Read and filter Elgato metadata.
        elgato = read_tsv(meta_elgato)
        validate_columns(
            elgato,
            ["Sample_ID", "ST"],
            meta_elgato,
        )

        elgato = elgato[["Sample_ID", "ST"]].copy()
        elgato = elgato[
            elgato["Sample_ID"].isin(samples)
        ].rename(columns={"Sample_ID": "ID"})

        validate_unique_ids(elgato, meta_elgato)

        # Merge Elgato metadata with user metadata.
        metadata = elgato.merge(
            user,
            on="ID",
            how="left",
            sort=False,
            validate="one_to_one",
        )

        # Read and filter extracted MLST alleles.
        alleles = read_tsv(genes)
        validate_columns(alleles, ["Sample_ID"], genes)

        alleles = alleles[
            alleles["Sample_ID"].isin(samples)
        ].copy()

        alleles = alleles.rename(
            columns={"Sample_ID": "ID"}
        )

        validate_unique_ids(alleles, genes)

        # Merge extracted alleles with metadata.
        metadata = metadata.merge(
            alleles,
            on="ID",
            how="left",
            sort=False,
            validate="one_to_one",
        )

    # Keep only requested sample IDs.
    metadata = metadata[
        metadata["ID"].isin(samples)
    ].copy()

    # Ensure that output IDs are unique.
    validate_unique_ids(metadata, "output metadata")

    # Ensure that ID is the first column and ST the second.
    metadata = metadata.drop(columns=["ST"], errors="ignore")
    metadata.insert(1, "ST", "NA")

    if strain == "Lp":
        # Restore ST values from Elgato metadata.
        elgato_st = read_tsv(meta_elgato)[["Sample_ID", "ST"]].rename(
            columns={"Sample_ID": "ID"}
        )

        metadata = metadata.drop(columns=["ST"])
        metadata = metadata.merge(
            elgato_st,
            on="ID",
            how="left",
            sort=False,
            validate="one_to_one",
        )

        metadata.insert(
            1,
            "ST",
            metadata.pop("ST"),
        )

    return metadata


def parse_arguments():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Merge user metadata, Elgato metadata and MLST alleles."
    )

    parser.add_argument(
        "--strain",
        required=True,
        help="Strain identifier.",
    )

    parser.add_argument(
        "--meta-user",
        required=True,
        help="User metadata TSV file.",
    )

    parser.add_argument(
        "--meta-elgato",
        default=None,
        help="Elgato metadata TSV file. Required for Lp.",
    )

    parser.add_argument(
        "--samples",
        required=True,
        nargs="+",
        help="Sample IDs to retain. Accepts space- or comma-separated IDs.",
    )

    parser.add_argument(
        "--genes",
        required=True,
        help="Extracted MLST alleles TSV file.",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output metadata TSV file.",
    )

    return parser.parse_args()


def main():
    """Run the metadata merging workflow."""
    args = parse_arguments()

    samples = parse_samples(args.samples)

    metadata = merge_metadata(
        strain=args.strain,
        meta_user=args.meta_user,
        meta_elgato=args.meta_elgato,
        samples=samples,
        genes=args.genes,
    )

    metadata.to_csv(
        args.output,
        sep="\t",
        index=False,
        na_rep="NA",
    )


if __name__ == "__main__":
    main()
