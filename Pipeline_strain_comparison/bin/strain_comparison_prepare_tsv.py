#!/usr/bin/env python3

"""
Prepare a merged cgMLST allele matrix from previous and NCBI results.

The script:
    - Identifies metadata samples missing from the previous matrix.
    - Keeps only genes listed in the genes list file.
    - Merges previous and NCBI allele matrices.
    - Preserves previous values when duplicate samples or genes exist.
    - Replaces missing allele values with 0.
    - Preserves sample IDs as strings, including leading zeros.
    - Writes a log of missing samples.
"""

import argparse
import logging
from pathlib import Path

import pandas as pd


def parse_arguments():
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description="Prepare a merged cgMLST allele matrix."
    )

    parser.add_argument(
        "--cgmlst",
        required=True,
        help="Previous cgMLST allele matrix."
    )

    parser.add_argument(
        "--metadata",
        required=True,
        help="Metadata file with samples ID."
    )

    parser.add_argument(
        "--other",
        required=True,
        help="NCBI cgMLST allele matrix, or 'none'."
    )

    parser.add_argument(
        "--genes",
        required=True,
        help="File containing one gene header per line."
    )

    parser.add_argument(
        "--comparison",
        required=True,
        help="Comparison identifier."
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output merged TSV file."
    )

    parser.add_argument(
        "--log",
        required=True,
        help="Output log TSV file."
    )

    return parser.parse_args()


def read_tsv(filepath):
    """
    Read a TSV file while preserving all values as strings.

    The first column is always interpreted as the sample ID.
    """

    try:
        df = pd.read_csv(
            filepath,
            sep="\t",
            dtype=str,
            keep_default_na=False
        )

    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=["ID"])

    if len(df.columns) == 0:
        raise ValueError(f"No columns found in: {filepath}")

    # Normalize the first column name.
    df = df.rename(columns={df.columns[0]: "ID"})

    # Remove surrounding whitespace from IDs.
    df["ID"] = df["ID"].astype(str).str.strip()

    return df


def read_gene_list(filepath):
    """Read the list of gene headers to retain."""

    with open(filepath, "r", encoding="utf-8") as handle:
        genes = [
            line.strip()
            for line in handle
            if line.strip()
        ]

    # Preserve order while removing duplicated gene names.
    return list(dict.fromkeys(genes))


def identify_missing_samples(metadata, previous, comparison):
    """
    Identify metadata samples absent from the previous matrix.
    """

    metadata_ids = metadata["ID"].drop_duplicates()

    previous_ids = set(previous["ID"])

    missing_ids = metadata_ids[
        ~metadata_ids.isin(previous_ids)
    ]

    missing = pd.DataFrame({
        "ID": missing_ids,
        "Comparison": comparison,
        "Reason": "Missing from previous cgMLST matrix"
    })

    return missing


def select_genes(df, genes):
    """Keep the ID column and requested gene columns."""

    available_genes = [
        gene for gene in genes
        if gene in df.columns and gene != "ID"
    ]

    return df[["ID"] + available_genes].copy()


def merge_matrices(previous, ncbi, genes):
    """
    Merge previous and NCBI matrices.

    Previous values have priority for duplicated sample IDs
    and duplicated gene columns.
    """

    previous = select_genes(previous, genes)
    ncbi = select_genes(ncbi, genes)

    # Keep only genes available in at least one matrix.
    selected_genes = [
        gene for gene in genes
        if gene in previous.columns or gene in ncbi.columns
    ]

    # Remove duplicated sample IDs, keeping the first occurrence.
    previous = previous.drop_duplicates(
        subset="ID",
        keep="first"
    )

    ncbi = ncbi.drop_duplicates(
        subset="ID",
        keep="first"
    )

    # Build the final sample order: previous first, then NCBI.
    previous_ids = set(previous["ID"])

    ncbi = ncbi[
        ~ncbi["ID"].isin(previous_ids)
    ]

    # Concatenate samples.
    merged = pd.concat(
        [previous, ncbi],
        ignore_index=True,
        sort=False
    )

    # Ensure all requested genes are present.
    for gene in selected_genes:
        if gene not in merged.columns:
            merged[gene] = "0"

    # Keep the requested gene order.
    merged = merged[["ID"] + selected_genes]

    # Replace empty values with 0.
    merged = merged.replace(
        r"^\s*$",
        "0",
        regex=True
    ).fillna("0")

    return merged


def initialize_output(filepath, header=None):
    """Create an empty output file, optionally with a header."""

    output_path = Path(filepath)

    if header:
        pd.DataFrame(columns=header).to_csv(
            output_path,
            sep="\t",
            index=False
        )
    else:
        output_path.touch()


def main():
    """Run the cgMLST matrix preparation."""

    args = parse_arguments()

    # Initialize all output files before processing.
    initialize_output(args.output, header=["ID"])
    initialize_output(args.log)

    # Read input files.
    metadata = read_tsv(args.metadata)
    previous = read_tsv(args.cgmlst)

    genes = read_gene_list(args.genes)

    # Identify samples missing from the previous matrix.
    missing = identify_missing_samples(
        metadata,
        previous,
        args.comparison
    )

    # Write missing samples log.
    missing.to_csv(
        args.log,
        sep="\t",
        index=False,
        header=False
    )

    # Read NCBI matrix only when provided and available.
    if (
        args.other.strip().lower() not in {"none", ""}
        and Path(args.other).is_file()
    ):
        ncbi = read_tsv(args.other)
    else:
        ncbi = pd.DataFrame(columns=["ID"])

    # Use NCBI only if at least one non-empty ID exists.
    if (
        "ID" in ncbi.columns
        and ncbi["ID"].str.strip().ne("").any()
    ):
        merged = merge_matrices(
            previous,
            ncbi,
            genes
        )
    else:
        merged = merge_matrices(
            previous,
            pd.DataFrame(columns=["ID"]),
            genes
        )

    # Write final matrix.
    merged.to_csv(
        args.output,
        sep="\t",
        index=False
    )

    logging.info(
        "Prepared cgMLST matrix: %s samples, %s genes.",
        len(merged),
        len(merged.columns) - 1
    )


if __name__ == "__main__":
    main()
