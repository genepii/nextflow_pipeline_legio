#!/usr/bin/env python3

"""
Extract variant statistics from Snippy directories and determine
whether Snippy core analysis can be performed.
"""

import argparse
import csv
from pathlib import Path


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Extract Snippy variant statistics and check core eligibility."
    )

    parser.add_argument(
        "--snippy-dirs",
        nargs="+",
        required=True,
        help="List of Snippy result directories."
    )
    parser.add_argument(
        "--variants-output",
        required=True,
        help="Output TSV containing variant statistics."
    )
    parser.add_argument(
        "--run-core-output",
        required=True,
        help="Output file containing 1 (run) or 0 (skip)."
    )
    parser.add_argument(
        "--log-output",
        required=True,
        help="Output log file."
    )
    parser.add_argument(
        "--comparison",
        required=True,
        help="Comparison identifier."
    )

    return parser.parse_args()


def extract_variants(snippy_dirs):
    samples = []
    headers = []

    for directory in snippy_dirs:
        directory = Path(directory)
        snps_file = directory / "snps.txt"

        # Keep sample identifiers as strings, including numeric identifiers.
        sample_id = str(directory.name)
        sample_variants = {}

        if snps_file.exists():
            with snps_file.open("r", encoding="utf-8") as handle:
                for line in handle:
                    if line.startswith("Variant"):
                        fields = line.rstrip("\r\n").split("\t", 1)

                        if len(fields) == 2:
                            variant_name = fields[0]
                            variant_value = fields[1].strip()

                            sample_variants[variant_name] = variant_value

                            if variant_name not in headers:
                                headers.append(variant_name)

        samples.append({
            "Samples ID": sample_id,
            "variants": sample_variants
        })

    return samples, headers


def determine_status(samples):
    n = len(samples)

    has_variant = any(
        sample["variants"].get("VariantTotal", "0").strip() != "0"
        for sample in samples
    )

    if n == 1:
        return 0, "ONLY ONE SAMPLE"

    if not has_variant:
        return 0, "NO VARIANT DETECTED"

    return 1, "OK"


def write_variants(samples, headers, output_file):
    columns = ["Samples ID"] + headers

    with open(output_file, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            extrasaction="ignore"
        )

        writer.writeheader()

        for sample in samples:
            row = {
                "Samples ID": str(sample["Samples ID"]),
                **{header: "0" for header in headers}
            }
            row.update(sample["variants"])
            writer.writerow(row)


def main():
    args = parse_arguments()

    samples, headers = extract_variants(args.snippy_dirs)

    run_core, status = determine_status(samples)

    write_variants(
        samples,
        headers,
        args.variants_output
    )

    Path(args.run_core_output).write_text(
        f"{run_core}\n",
        encoding="utf-8"
    )

    log_file = Path(args.log_output)

    if run_core == 0:
        log_file.write_text(
            f"{args.comparison}\t{status}\n",
            encoding="utf-8"
        )
    else:
        log_file.touch()

if __name__ == "__main__":
    main()
