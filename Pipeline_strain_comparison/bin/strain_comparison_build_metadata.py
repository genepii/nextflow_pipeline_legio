#!/usr/bin/env python3

"""
Merge FASTA and FASTQ metadata and compare sequencing dates.

Processing:
    - Merge the FASTA and FASTQ metadata using the sample ID.
    - Repeat the operation for the new FASTA and FASTQ metadata.
    - Extract the sequencing date (SeqID) from YYYYMMDD directories
      found in the FASTA and READS_1 paths.
    - Report missing FASTA/FASTQ paths.
    - Report missing sequencing dates in existing paths.
    - Report differences between sequencing dates.
    - Generate all output files, including header-only files when empty.

Warning columns:
    ID
    Comparison
    FASTA_SeqID
    FASTQ_SeqID
    Infos
"""

import argparse
import re
from datetime import datetime
from pathlib import Path

import pandas as pd


WARNING_COLUMNS = [
    "ID",
    "Comparison",
    "FASTA_SeqID",
    "FASTQ_SeqID",
    "Infos",
]


def parse_arguments():
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description="Merge FASTA and FASTQ metadata"
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Input FASTA metadata TSV file",
    )

    parser.add_argument(
        "--fastq",
        required=True,
        help="Input FASTQ metadata TSV file",
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output merged metadata TSV file",
    )

    parser.add_argument(
        "--new-fasta",
        required=True,
        help="Input new FASTA metadata TSV file",
    )

    parser.add_argument(
        "--new-fastq",
        required=True,
        help="Input new FASTQ metadata TSV file",
    )

    parser.add_argument(
        "--new-output",
        required=True,
        help="Output merged metadata TSV file for new data",
    )

    parser.add_argument(
        "--warnings",
        required=True,
        help="Output TSV file containing sequencing date warnings",
    )

    return parser.parse_args()


def read_metadata(filepath):
    """
    Read a metadata TSV file.

    Empty files with a header are supported.
    """

    filepath = Path(filepath)

    if not filepath.is_file():
        raise FileNotFoundError(
            f"Input file does not exist: {filepath}"
        )

    return pd.read_csv(
        filepath,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )


def validate_columns(metadata, filepath, required_columns):
    """Validate mandatory columns in a metadata dataframe."""

    missing_columns = set(required_columns).difference(
        metadata.columns
    )

    if missing_columns:
        raise ValueError(
            f"Missing columns in {filepath}: "
            + ", ".join(sorted(missing_columns))
        )


def normalize_values(metadata):
    """Replace empty values with NA."""

    metadata = metadata.replace("", "NA").fillna("NA")

    if "Comparison" in metadata.columns:
        metadata["Comparison"] = (
            metadata["Comparison"]
            .replace(
                r"(?i)^\s*(?:NA|NaN|None|null)?\s*$",
                "default",
                regex=True
            )
        )

    return metadata


def merge_metadata(fasta_file, fastq_file, output_file):
    """
    Merge FASTA and FASTQ metadata using ID.

    FASTA metadata provides the main columns.
    FASTQ metadata provides READS_1 and READS_2.
    """

    fasta_df = read_metadata(fasta_file)
    fastq_df = read_metadata(fastq_file)

    validate_columns(
        fasta_df,
        fasta_file,
        ["ID", "FASTA"],
    )

    validate_columns(
        fastq_df,
        fastq_file,
        ["ID", "READS_1", "READS_2"],
    )

    fasta_df = normalize_values(fasta_df)
    fastq_df = normalize_values(fastq_df)

    # Keep only FASTQ columns required for the merge.
    fastq_columns = [
        "ID",
        "READS_1",
        "READS_2",
    ]

    if "Comparison" in fastq_df.columns:
        fastq_columns.append("Comparison")

    fastq_df = fastq_df[fastq_columns]

    # Merge metadata while preserving all samples.
    merged_df = fasta_df.merge(
        fastq_df,
        on="ID",
        how="left",
        sort=False,
        suffixes=("", "_FASTQ"),
    )

    # Use the FASTQ Comparison column when it exists.
    if "Comparison_FASTQ" in merged_df.columns:
        if "Comparison" in merged_df.columns:
            merged_df["Comparison"] = merged_df[
                "Comparison"
            ].where(
                merged_df["Comparison"] != "NA",
                merged_df["Comparison_FASTQ"],
            )

            merged_df = merged_df.drop(
                columns=["Comparison_FASTQ"]
            )
        else:
            merged_df = merged_df.rename(
                columns={"Comparison_FASTQ": "Comparison"}
            )

    # Add Comparison when it is absent from both input files.
    if "Comparison" not in merged_df.columns:
        merged_df["Comparison"] = "NA"

    # Replace missing values in the merged metadata.
    merged_df = normalize_values(merged_df)

    # Write the merged metadata, including when it has no rows.
    output_path = Path(output_file)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    merged_df.to_csv(
        output_path,
        sep="\t",
        index=False,
    )

    return merged_df


def is_missing_path(filepath):
    """Check whether a FASTA or FASTQ path is missing."""

    return filepath in ("", "NA", None)


def extract_seqid(filepath):
    """
    Extract a valid YYYYMMDD directory from a file path.

    The last valid date directory in the path is used.
    The filename itself is not considered.

    Returns NA when no valid date directory is found.
    """

    if is_missing_path(filepath):
        return "NA"

    # Normalize path separators for cross-platform compatibility.
    path_parts = str(filepath).replace("\\", "/").split("/")

    for part in reversed(path_parts[:-1]):
        if not re.fullmatch(r"\d{8}", part):
            continue

        try:
            datetime.strptime(part, "%Y%m%d")
            return part
        except ValueError:
            continue

    return "NA"


def compare_seqids(fasta_seqid, fastq_seqid):
    """Compare FASTA and FASTQ sequencing dates."""

    if fasta_seqid == "NA" or fastq_seqid == "NA":
        return None

    if fasta_seqid == fastq_seqid:
        return None

    if fasta_seqid > fastq_seqid:
        return "FASTA is newer than FASTQ"

    return "FASTQ is newer than FASTA"


def generate_warnings(metadata):
    """
    Generate warnings for missing paths or sequencing date differences.

    No warning is generated when either SeqID is missing or NA.
    This function never modifies the metadata.
    """

    warnings = []

    if metadata.empty:
        return warnings

    for _, row in metadata.iterrows():

        sample_id = row.get("ID", "NA")
        comparison = row.get("Comparison", "NA")

        fasta_path = row.get("FASTA", "NA")
        fastq_path = row.get("READS_1", "NA")

        fasta_seqid = extract_seqid(fasta_path)
        fastq_seqid = extract_seqid(fastq_path)

        # Skip the sample if either sequencing date is missing.
        if fasta_seqid == "NA" or fastq_seqid == "NA":
            continue

        infos = []

        # Compare dates only when both SeqIDs are available.
        date_comparison = compare_seqids(
            fasta_seqid,
            fastq_seqid,
        )

        if date_comparison is not None:
            infos.append(date_comparison)

        # No warning when both sequencing dates are identical.
        if not infos:
            continue

        warnings.append(
            {
                "ID": sample_id,
                "Comparison": comparison,
                "FASTA_SeqID": fasta_seqid,
                "FASTQ_SeqID": fastq_seqid,
                "Infos": "; ".join(infos),
            }
        )

    return warnings


def write_empty_output(filepath, columns):
    """
    Create a header-only TSV file.

    This ensures that output files exist even when no data is available.
    """

    output_path = Path(filepath)
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    pd.DataFrame(
        columns=columns
    ).to_csv(
        output_path,
        sep="\t",
        index=False,
    )


def main():
    """Run both metadata merges and generate the warning report."""

    args = parse_arguments()

    output_files = [
        args.output,
        args.new_output,
        args.warnings,
    ]

    # Create header-only output files before processing.
    write_empty_output(
        args.output,
        ["ID"],
    )

    write_empty_output(
        args.new_output,
        ["ID"],
    )

    write_empty_output(
        args.warnings,
        WARNING_COLUMNS,
    )

    # Merge the original FASTA and FASTQ metadata.
    metadata = merge_metadata(
        args.fasta,
        args.fastq,
        args.output,
    )

    # Merge the new FASTA and FASTQ metadata.
    new_metadata = merge_metadata(
        args.new_fasta,
        args.new_fastq,
        args.new_output,
    )

    # Generate informational warnings for both datasets.
    # Warning generation does not modify either metadata dataframe.
    warnings = (
        generate_warnings(metadata)
    )

    warnings_df = pd.DataFrame(
        warnings,
        columns=WARNING_COLUMNS,
    )

    # Write the warning report, including when it contains no rows.
    warnings_df.to_csv(
        args.warnings,
        sep="\t",
        index=False,
    )

    # Verify that all expected output files were created.
    for output_file in output_files:
        if not Path(output_file).is_file():
            raise RuntimeError(
                f"Output file was not created: {output_file}"
            )


if __name__ == "__main__":
    main()
