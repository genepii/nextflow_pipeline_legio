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
    - Optionally keeps only samples belonging to the requested comparison.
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
        help="Metadata file with sample IDs."
    )

    parser.add_argument(
        "--other",
        required=False,
        default=None,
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
        "--only",
        type=lambda x: x.lower() in {"true", "1", "yes"},
        default=False,
        help="Keep only samples belonging to the requested comparison (default: False)."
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
    """Read a TSV file while preserving all values as strings."""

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

    df = df.rename(columns={df.columns[0]: "ID"})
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

    return list(dict.fromkeys(genes))


def identify_missing_samples(metadata, previous, comparison):
    """Identify metadata samples absent from the previous matrix."""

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


def select_comparison_samples(metadata, previous, comparison):
    """Keep only previous matrix samples belonging to the comparison."""

    if "Comparison" not in metadata.columns:
        raise ValueError(
            "Metadata must contain a 'Comparison' column when --only True."
        )

    comparison_ids = set(
        metadata.loc[
            metadata["Comparison"].str.strip() == comparison,
            "ID"
        ]
    )

    return previous[
        previous["ID"].isin(comparison_ids)
    ].copy()


def select_genes(df, genes):
    """Keep the ID column and requested gene columns."""

    available_genes = [
        gene for gene in genes
        if gene in df.columns and gene != "ID"
    ]

    return df[["ID"] + available_genes].copy()


def merge_matrices(previous, ncbi, genes):
    """Merge previous and NCBI matrices, prioritizing previous values."""

    previous = select_genes(previous, genes)
    ncbi = select_genes(ncbi, genes)

    selected_genes = [
        gene for gene in genes
        if gene in previous.columns or gene in ncbi.columns
    ]

    previous = previous.drop_duplicates(
        subset="ID",
        keep="first"
    )

    ncbi = ncbi.drop_duplicates(
        subset="ID",
        keep="first"
    )

    previous_ids = set(previous["ID"])

    ncbi = ncbi[
        ~ncbi["ID"].isin(previous_ids)
    ]

    merged = pd.concat(
        [previous, ncbi],
        ignore_index=True,
        sort=False
    )

    for gene in selected_genes:
        if gene not in merged.columns:
            merged[gene] = "0"

    merged = merged[["ID"] + selected_genes]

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

    initialize_output(args.output, header=["ID"])
    initialize_output(args.log)

    metadata = read_tsv(args.metadata)
    previous = read_tsv(args.cgmlst)
    genes = read_gene_list(args.genes)

    missing = identify_missing_samples(
        metadata,
        previous,
        args.comparison
    )

    missing.to_csv(
        args.log,
        sep="\t",
        index=False,
        header=False
    )

    # Optionally filter samples by comparison.
    if args.only:
        previous = select_comparison_samples(
            metadata,
            previous,
            args.comparison
        )

    # Read NCBI matrix only when provided and available.
    if (
        args.other
        and args.other.strip().lower() != "none"
        and Path(args.other).is_file()
    ):
        ncbi = read_tsv(args.other)
    else:
        ncbi = pd.DataFrame(columns=["ID"])

    merged = merge_matrices(
        previous,
        ncbi,
        genes
    )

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
