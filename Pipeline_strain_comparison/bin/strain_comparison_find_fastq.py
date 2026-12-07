#!/usr/bin/env python3

"""
Recursively search FASTQ files using configurable naming rules.

Select the newest complete R1/R2 pair for each sample and copy
both files to the output directory.

DEBUG.log contains detailed information for sample IDs containing
the configured DEBUG_SAMPLE_ID.
"""

from pathlib import Path
import argparse
import fnmatch
import glob
import re
import shutil

import pandas as pd


DEBUG_SAMPLE_ID = "-"


def is_debug_sample(value):
    """Check whether a value belongs to the debug target."""
    return DEBUG_SAMPLE_ID in str(value)


def debug_log(debug_log, message=""):
    """Write and flush a message to the debug log."""
    debug_log.write(f"{message}\n")
    debug_log.flush()


def parse_arguments():
    """Parse command line arguments."""

    parser = argparse.ArgumentParser(
        description="Find and copy FASTQ R1/R2 pairs"
    )

    parser.add_argument("--metadata", required=True,
                        help="Input metadata TSV file")
    parser.add_argument("--output", required=True,
                        help="Output metadata TSV file")
    parser.add_argument("--copy", required=True,
                        help="Directory where selected FASTQ files are copied")
    parser.add_argument("--directories", nargs="+", required=True,
                        help="FASTQ search directories or paths containing '*'")
    parser.add_argument("--prefix", nargs="+", default=["false"],
                        help="FASTQ filename prefixes")
    parser.add_argument("--suffix", nargs="+", default=["false"],
                        help="FASTQ filename suffix patterns")
    parser.add_argument("--extensions", nargs="+", default=["false"],
                        help="FASTQ filename extension patterns")

    return parser.parse_args()


def expand_R_pattern(pattern):
    """Expand R{1,2} notation into R1 and R2 patterns."""

    if "R{1,2}" not in pattern:
        return [pattern]

    return [
        pattern.replace("R{1,2}", "R1"),
        pattern.replace("R{1,2}", "R2")
    ]


def build_sample_patterns(sample_id, prefixes, suffixes, extensions):
    """Generate possible FASTQ filenames for one sample."""

    if prefixes == ["false"]:
        prefixes = [""]

    if suffixes == ["false"]:
        suffixes = [""]

    if extensions == ["false"]:
        extensions = [""]

    patterns = []

    for prefix in prefixes:
        for suffix in suffixes:
            for expanded_suffix in expand_R_pattern(suffix):
                for extension in extensions:
                    patterns.append(
                        f"{prefix}{sample_id}{expanded_suffix}{extension}"
                    )

    return patterns


def detect_read(filename):
    """Identify FASTQ read direction."""

    if re.search(r"R1", filename):
        return "R1"

    if re.search(r"R2", filename):
        return "R2"

    if re.search(r"_1(\D|$)", filename):
        return "R1"

    if re.search(r"_2(\D|$)", filename):
        return "R2"

    return None


def expand_directories(directories, debug_log=None):
    """Expand directory paths containing glob wildcards."""

    expanded_directories = []

    for directory in directories:

        matches = glob.glob(directory, recursive=True)

        if debug_log:
            debug_log_write = debug_log
            debug_log_write(f"INPUT DIRECTORY: {directory}")
            debug_log_write(f"GLOB MATCHES: {matches}")

        for match in matches:

            path = Path(match)

            if path.is_dir():
                expanded_directories.append(path)

                if debug_log:
                    debug_log(f"ACCEPTED DIRECTORY: {path}")

    result = list(dict.fromkeys(expanded_directories))

    if debug_log:
        debug_log(f"FINAL SEARCH DIRECTORIES: {result}")

    return result


def find_fastq_files(directories, sample_patterns, debug_log):
    """
    Search FASTQ files and select complete R1/R2 pairs.

    More specific sample IDs are matched first.
    The pair with the newest R1 file is selected.
    """

    candidates = {}

    debug_log("========== BUILD PATTERN LOOKUP ==========")

    # Sort sample IDs by decreasing length.
    # This ensures that XXX-col2 is tested before XXX.
    sorted_samples = sorted(
        sample_patterns,
        key=len,
        reverse=True
    )

    pattern_lookup = []

    for sample_id in sorted_samples:

        for pattern in sample_patterns[sample_id]:

            pattern_lookup.append((pattern, sample_id))

            if is_debug_sample(sample_id):
                debug_log(
                    f"LOOKUP ENTRY: {pattern!r} -> {sample_id!r}"
                )

    debug_log(f"TOTAL PATTERNS IN LOOKUP: {len(pattern_lookup)}")
    debug_log("SAMPLE MATCHING PRIORITY:")

    for sample_id in sorted_samples:
        if is_debug_sample(sample_id):
            debug_log(f"  {sample_id!r} (length={len(sample_id)})")

    search_directories = expand_directories(
        directories,
        debug_log
    )

    debug_log("========== SEARCH FASTQ FILES ==========")

    for root in search_directories:

        debug_log(f"SEARCH ROOT: {root}")

        for file in root.rglob("*"):

            if not file.is_file():
                continue

            debug_file = is_debug_sample(file.name)

            if debug_file:
                debug_log("----------------------------------------")
                debug_log(f"FILE: {file.name}")
                debug_log(f"FULL PATH: {file.resolve()}")
                debug_log(f"PARENT: {file.parent}")

                matching_patterns = [
                    sample_pattern
                    for sample_id, patterns in sample_patterns.items()
                    if is_debug_sample(sample_id)
                    for sample_pattern in patterns
                    if fnmatch.fnmatch(file.name, sample_pattern)
                ]

                debug_log(
                    f"MATCHING DEBUG SAMPLE PATTERNS: {matching_patterns}"
                )
                debug_log(f"DETECTED READ: {detect_read(file.name)}")

            sample = None
            assigned_pattern = None

            # Match using the longest sample IDs first.
            for pattern, sample_id in pattern_lookup:

                if fnmatch.fnmatch(file.name, pattern):
                    sample = sample_id
                    assigned_pattern = pattern
                    break

            if debug_file:
                debug_log(f"ASSIGNED SAMPLE: {sample!r}")
                debug_log(f"ASSIGNED PATTERN: {assigned_pattern!r}")

            if sample is None:
                if debug_file:
                    debug_log("RESULT: NO SAMPLE MATCH")
                continue

            read = detect_read(file.name)

            if debug_file:
                debug_log(f"DETECTED READ AFTER MATCH: {read!r}")

            if read is None:
                if debug_file:
                    debug_log("RESULT: READ NOT DETECTED")
                continue

            key = (sample, file.parent)

            if debug_file:
                debug_log(f"CANDIDATE KEY: {key!r}")

            candidates.setdefault(key, {})

            mtime = file.stat().st_mtime

            if debug_file:
                debug_log(f"FILE MTIME: {mtime}")
                debug_log(
                    f"EXISTING READS FOR KEY: {list(candidates[key])}"
                )

            if (
                read not in candidates[key]
                or mtime > candidates[key][read][0]
            ):
                candidates[key][read] = (mtime, file)

                if debug_file:
                    debug_log(
                        f"STORED CANDIDATE: SAMPLE={sample!r}, "
                        f"READ={read}, FILE={file}"
                    )
            elif debug_file:
                debug_log(f"IGNORED OLDER FILE: {file}")

    debug_log("========== CANDIDATES ==========")

    for (sample, directory), reads in candidates.items():

        if is_debug_sample(sample):
            debug_log(f"SAMPLE: {sample!r}")
            debug_log(f"DIRECTORY: {directory}")
            debug_log(f"READS: {list(reads)}")

            for read, (mtime, file) in reads.items():
                debug_log(
                    f"{read}: MTIME={mtime}, FILE={file}"
                )

    debug_log("========== SELECT PAIRS ==========")

    selected_pairs = {}

    for (sample, directory), reads in candidates.items():

        if is_debug_sample(sample):
            debug_log("----------------------------------------")
            debug_log(f"CHECK SAMPLE: {sample!r}")
            debug_log(f"DIRECTORY: {directory}")
            debug_log(f"AVAILABLE READS: {list(reads)}")

        if "R1" not in reads or "R2" not in reads:

            if is_debug_sample(sample):
                debug_log("PAIR REJECTED: R1 or R2 missing")

            continue

        r1_mtime, r1_file = reads["R1"]
        r2_file = reads["R2"][1]

        if is_debug_sample(sample):
            debug_log(f"COMPLETE R1: {r1_file}")
            debug_log(f"COMPLETE R2: {r2_file}")
            debug_log(f"R1 MTIME: {r1_mtime}")

        if (
            sample not in selected_pairs
            or r1_mtime > selected_pairs[sample][0]
        ):
            selected_pairs[sample] = (
                r1_mtime,
                r1_file,
                r2_file
            )

            if is_debug_sample(sample):
                debug_log("PAIR SELECTED")
        elif is_debug_sample(sample):
            debug_log("PAIR REJECTED: OLDER R1")

    debug_log("========== SELECTED PAIRS ==========")

    for sample, (_, r1_file, r2_file) in selected_pairs.items():

        if is_debug_sample(sample):
            debug_log(f"SAMPLE: {sample!r}")
            debug_log(f"SELECTED R1: {r1_file}")
            debug_log(f"SELECTED R2: {r2_file}")

    fastq_files = {
        (sample, read): file
        for sample, (_, r1_file, r2_file) in selected_pairs.items()
        for read, file in (
            ("R1", r1_file),
            ("R2", r2_file)
        )
    }

    debug_log("========== FASTQ FILES RESULT ==========")

    for key, file in fastq_files.items():

        if is_debug_sample(key[0]):
            debug_log(f"RESULT KEY: {key!r}")
            debug_log(f"RESULT FILE: {file}")

    return fastq_files


def copy_fastq_files(fastq_files, output_directory, debug_log):
    """Copy selected FASTQ files and retain their original paths."""

    output_directory = Path(output_directory)

    output_directory.mkdir(parents=True, exist_ok=True)

    copied_files = {}
    original_files = {}

    debug_log("========== COPY FASTQ FILES ==========")
    debug_log(f"OUTPUT DIRECTORY: {output_directory.resolve()}")

    for key, fastq in fastq_files.items():

        destination = output_directory / fastq.name

        if is_debug_sample(key[0]):
            debug_log("----------------------------------------")
            debug_log(f"COPY KEY: {key!r}")
            debug_log(f"SOURCE: {fastq}")
            debug_log(f"DESTINATION: {destination}")

        shutil.copy2(fastq, destination)

        copied_files[key] = str(destination.resolve())
        original_files[key] = str(fastq.resolve())

        if is_debug_sample(key[0]):
            debug_log(f"COPIED PATH: {copied_files[key]!r}")
            debug_log(f"ORIGINAL PATH: {original_files[key]!r}")
            debug_log(f"DESTINATION EXISTS: {destination.exists()}")

    debug_log("========== COPY RESULTS ==========")

    for key in copied_files:

        if is_debug_sample(key[0]):
            debug_log(f"KEY: {key!r}")
            debug_log(f"COPIED: {copied_files[key]!r}")
            debug_log(f"ORIGINAL: {original_files[key]!r}")

    return copied_files, original_files


def main():

    args = parse_arguments()

    with open("DEBUG.log", "w", encoding="utf-8") as debug_log_file:

        def log(message=""):
            debug_log(debug_log_file, message)

        log("========================================")
        log("DEBUG SESSION")
        log(f"TARGET ID: {DEBUG_SAMPLE_ID}")
        log("========================================")

        log("========== READ METADATA ==========")
        log(f"METADATA FILE: {args.metadata}")

        metadata = pd.read_csv(
            args.metadata,
            sep="\t",
            dtype=str
        ).fillna("NA")

        log(f"METADATA COLUMNS: {list(metadata.columns)}")
        log(f"METADATA ROW COUNT: {len(metadata)}")

        required_columns = {"ID"}

        missing_columns = required_columns.difference(metadata.columns)

        if missing_columns:
            raise ValueError(
                "Missing required metadata columns: "
                + ", ".join(sorted(missing_columns))
            )

        log("========== TARGET METADATA ROWS ==========")

        for index, row in metadata.iterrows():

            if is_debug_sample(row["ID"]):
                log(f"ROW INDEX: {index}")
                log(f"METADATA ID: {row['ID']!r}")
                log(f"METADATA ROW: {row.to_dict()}")

        log("========== GENERATE SAMPLE PATTERNS ==========")

        sample_patterns = {}

        for index, row in metadata.iterrows():

            sample_id = row["ID"]

            sample_patterns[sample_id] = build_sample_patterns(
                sample_id,
                args.prefix,
                args.suffix,
                args.extensions
            )

            if is_debug_sample(sample_id):
                log("----------------------------------------")
                log(f"SAMPLE ID: {sample_id!r}")
                log(f"GENERATED PATTERNS: {sample_patterns[sample_id]}")
                log(f"METADATA INDEX: {index}")

        log(f"TOTAL SAMPLES WITH PATTERNS: {len(sample_patterns)}")

        fastq_files = find_fastq_files(
            args.directories,
            sample_patterns,
            log
        )

        fastq_index, realpath_index = copy_fastq_files(
            fastq_files,
            args.copy,
            log
        )

        log("========== INDEX DICTIONARIES ==========")

        for key, value in fastq_index.items():

            if is_debug_sample(key[0]):
                log(f"FASTQ INDEX KEY: {key!r}")
                log(f"FASTQ INDEX VALUE: {value!r}")

        for key, value in realpath_index.items():

            if is_debug_sample(key[0]):
                log(f"REALPATH INDEX KEY: {key!r}")
                log(f"REALPATH INDEX VALUE: {value!r}")

        log("========== BUILD METADATA OUTPUT ==========")

        reads_1 = []
        reads_2 = []
        real_reads_1 = []
        real_reads_2 = []

        for index, sample_id in enumerate(metadata["ID"]):

            r1_key = (sample_id, "R1")
            r2_key = (sample_id, "R2")

            copied_r1 = fastq_index.get(r1_key, "NA")
            copied_r2 = fastq_index.get(r2_key, "NA")

            original_r1 = realpath_index.get(r1_key, "NA")
            original_r2 = realpath_index.get(r2_key, "NA")

            reads_1.append(copied_r1)
            reads_2.append(copied_r2)

            real_reads_1.append(original_r1)
            real_reads_2.append(original_r2)

            if is_debug_sample(sample_id):

                log("----------------------------------------")
                log(f"ROW INDEX: {index}")
                log(f"METADATA ID: {sample_id!r}")
                log(f"R1 LOOKUP KEY: {r1_key!r}")
                log(f"R1 KEY EXISTS IN FASTQ INDEX: {r1_key in fastq_index}")
                log(f"R1 KEY EXISTS IN REALPATH INDEX: {r1_key in realpath_index}")
                log(f"R1 COPIED VALUE: {copied_r1!r}")
                log(f"R1 ORIGINAL VALUE: {original_r1!r}")

                log(f"R2 LOOKUP KEY: {r2_key!r}")
                log(f"R2 KEY EXISTS IN FASTQ INDEX: {r2_key in fastq_index}")
                log(f"R2 KEY EXISTS IN REALPATH INDEX: {r2_key in realpath_index}")
                log(f"R2 COPIED VALUE: {copied_r2!r}")
                log(f"R2 ORIGINAL VALUE: {original_r2!r}")

                available_keys = [
                    key for key in realpath_index
                    if key[0] == sample_id
                ]

                log(f"AVAILABLE REALPATH KEYS FOR SAMPLE: {available_keys}")

        metadata["READS_1"] = reads_1
        metadata["READS_2"] = reads_2

        log("========== WRITE MAIN OUTPUT ==========")
        log(f"OUTPUT FILE: {args.output}")

        metadata.to_csv(
            args.output,
            sep="\t",
            index=False
        )

        log(f"MAIN OUTPUT EXISTS: {Path(args.output).exists()}")

        realpath_metadata = metadata.copy()

        realpath_metadata["READS_1"] = real_reads_1
        realpath_metadata["READS_2"] = real_reads_2

        output_path = Path(args.output)

        realpath_output = output_path.with_name(
            f"RealPath_{output_path.name}"
        )

        log("========== WRITE REALPATH OUTPUT ==========")
        log(f"REALPATH OUTPUT FILE: {realpath_output}")

        realpath_metadata.to_csv(
            realpath_output,
            sep="\t",
            index=False
        )

        log("========== FINAL OUTPUT VALUES ==========")

        for index, row in realpath_metadata.iterrows():

            if is_debug_sample(row["ID"]):
                log(f"ROW INDEX: {index}")
                log(f"FINAL ID: {row['ID']!r}")
                log(f"FINAL READS_1: {row['READS_1']!r}")
                log(f"FINAL READS_2: {row['READS_2']!r}")

        log(f"REALPATH OUTPUT EXISTS: {realpath_output.exists()}")
        log("========== END DEBUG SESSION ==========")


if __name__ == "__main__":
    main()
