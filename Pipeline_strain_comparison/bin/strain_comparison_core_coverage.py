#!/usr/bin/env python3

"""
Calculate core genome coverage from Snippy-Core results.

Inputs:
- core.full.aln: Full core genome alignment in FASTA format.
- core.txt: Snippy-Core statistics table.

Output:
- coverage.stats: Original core.txt table with an additional
  CORE_COVERAGE (%) column.

Core coverage is calculated as the proportion of reference genome
positions containing A, C, G or T in every aligned sequence.
"""

import argparse
import csv
from pathlib import Path


def parse_arguments():
    """
    Parse command-line arguments.
    """

    parser = argparse.ArgumentParser(
        description="Calculate core genome coverage from Snippy-Core results."
    )

    parser.add_argument(
        "--alignment",
        required=True,
        type=Path,
        help="Path to core.full.aln."
    )

    parser.add_argument(
        "--core",
        required=True,
        type=Path,
        help="Path to core.txt."
    )

    parser.add_argument(
        "--output",
        required=True,
        type=Path,
        help="Output TSV file containing core coverage statistics."
    )

    return parser.parse_args()


def read_alignment(alignment_file):
    """
    Read a FASTA alignment and return its sequences.
    """

    sequences = []
    current_sequence = []

    with alignment_file.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_sequence:
                    sequences.append("".join(current_sequence).upper())

                current_sequence = []

            else:
                if not current_sequence and not sequences and not line:
                    continue

                current_sequence.append(line)

        if current_sequence:
            sequences.append("".join(current_sequence).upper())

    if not sequences:
        raise ValueError("No sequences found in the alignment.")

    lengths = {len(sequence) for sequence in sequences}

    if len(lengths) != 1:
        raise ValueError("Sequences in the alignment have different lengths.")

    return sequences


def calculate_core_length(sequences):
    """
    Count alignment positions with A, C, G or T in every sequence.
    """

    valid_bases = {"A", "C", "G", "T"}

    alignment_length = len(sequences[0])

    core_length = sum(
        all(sequence[position] in valid_bases for sequence in sequences)
        for position in range(alignment_length)
    )

    return core_length


def get_reference_length(core_file):
    """
    Retrieve the reference genome length from core.txt.
    """

    with core_file.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if not reader.fieldnames or "LENGTH" not in reader.fieldnames:
            raise ValueError("Missing LENGTH column in core.txt.")

        rows = list(reader)

    if not rows:
        raise ValueError("No data found in core.txt.")

    reference_row = next(
        (
            row for row in rows
            if row.get("ID", "").strip() == "Reference"
        ),
        rows[0]
    )

    try:
        reference_length = int(reference_row["LENGTH"])
    except (ValueError, TypeError):
        raise ValueError("Invalid reference genome length in core.txt.")

    if reference_length <= 0:
        raise ValueError("Reference genome length must be positive.")

    return reference_length, rows, reader.fieldnames


def write_output(rows, headers, coverage, output_file):
    """
    Write the original core statistics with an additional coverage column.
    """

    coverage_column = "CORE_COVERAGE (%)"

    # Avoid duplicating the column if it already exists.
    headers = [header for header in headers if header != coverage_column]
    headers.append(coverage_column)

    output_file.parent.mkdir(parents=True, exist_ok=True)

    with output_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=headers,
            delimiter="\t",
            extrasaction="ignore"
        )

        writer.writeheader()

        for row in rows:
            output_row = dict(row)

            # The reference is not a sample.
            if row.get("ID", "").strip() == "Reference":
                output_row[coverage_column] = "NA"
            else:
                output_row[coverage_column] = f"{coverage:.2f}"

            writer.writerow(output_row)


def main():
    """
    Execute core genome coverage calculation.
    """

    args = parse_arguments()

    # Retrieve reference genome length and original statistics.
    reference_length, rows, headers = get_reference_length(args.core)

    # Read the full core alignment.
    sequences = read_alignment(args.alignment)

    # Calculate the number of positions shared by all sequences.
    core_length = calculate_core_length(sequences)

    # Calculate the proportion of the reference genome covered by the core.
    coverage = (core_length / reference_length) * 100

    # Write the extended statistics table.
    write_output(
        rows,
        headers,
        coverage,
        args.output
    )


if __name__ == "__main__":
    main()
