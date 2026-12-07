#!/usr/bin/env python3

"""
Merge cgMLST profiles and update sample metadata.

Processing rules:

1. If previous metadata is missing (--old-meta None):
   - Copy the complete new metadata file.
   - Set Seq_ID to the extracted sequencing date (or "NA" if unavailable).
   - Set Analyse_ID to the current analysis date.
   - Merge all new cgMLST profiles with the previous profiles.
   - Replace previous profiles when their IDs are present in the new TSV.

2. If previous metadata is available:
   - Add IDs that do not exist in previous metadata.
   - Replace existing metadata when the previous Seq_ID is missing
     or older than the current Seq_ID, when a current sequencing date exists.
   - If no current sequencing date is available, preserve existing metadata
     with a populated Seq_ID.
   - Otherwise, preserve the previous metadata.
   - Apply exactly the same add/replace/preserve decisions to cgMLST profiles.
   - The absence of previous cgMLST profiles does not modify metadata decisions.

Warnings:
   - Record missing previous files.
   - Record added metadata IDs.
   - Record replaced metadata IDs and their previous Seq_ID and Analyse_ID.
   - Record replaced cgMLST profiles when previous metadata is missing.
"""

import argparse
import re
from datetime import datetime

import pandas as pd


WARNING_COLUMNS = [
    "Type",
    "ID",
    "Old_Seq_ID",
    "Old_Analyse_ID",
    "Message",
]


def is_missing(value):
    """Return True if a value represents a missing value."""
    return pd.isna(value) or str(value).strip().upper() in {
        "",
        "NA",
        "NAN",
        "NONE",
    }


def validate_unique_ids(df, filepath):
    """Ensure that sample IDs are unique within a file."""
    duplicated = df.loc[df["ID"].duplicated(), "ID"].tolist()

    if duplicated:
        raise ValueError(
            f"Duplicate sample IDs found in {filepath}: "
            f"{', '.join(duplicated)}"
        )


def read_metadata(filepath):
    """Read metadata while preserving sample IDs as strings."""
    df = pd.read_csv(
        filepath,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(df.columns) == 0:
        raise ValueError(f"Metadata file is empty: {filepath}")

    df.columns = df.columns.str.strip()

    if "ID" not in df.columns:
        raise ValueError(
            f"Metadata file must contain an 'ID' column: {filepath}"
        )

    df["ID"] = df["ID"].astype(str).str.strip()

    if df["ID"].eq("").any():
        raise ValueError(
            f"Empty sample ID found in metadata file: {filepath}"
        )

    for column in df.columns:
        if column != "ID":
            df[column] = df[column].apply(
                lambda value: "NA" if is_missing(value) else value
            )

    validate_unique_ids(df, filepath)

    return df


def read_profiles(filepath):
    """Read cgMLST profiles and replace empty allele values with zero."""
    df = pd.read_csv(
        filepath,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(df.columns) == 0:
        raise ValueError(
            f"cgMLST profile file is empty: {filepath}"
        )

    # The first column is always the sample ID, regardless of its header.
    df = df.rename(columns={df.columns[0]: "ID"})

    df["ID"] = df["ID"].astype(str).str.strip()

    if df["ID"].eq("").any():
        raise ValueError(
            f"Empty sample ID found in cgMLST profile file: {filepath}"
        )

    for column in df.columns[1:]:
        df[column] = df[column].apply(
            lambda value: "0" if is_missing(value) else value
        )

    validate_unique_ids(df, filepath)

    return df


def validate_date(value, column, sample_id):
    """Validate a date using the YYYYMMDD format."""
    if is_missing(value):
        return None

    value = str(value).strip()

    try:
        return datetime.strptime(value, "%Y%m%d")
    except ValueError as exc:
        raise ValueError(
            f"Invalid {column} for sample {sample_id}: "
            f"'{value}'. Expected format: YYYYMMDD."
        ) from exc


def validate_date_argument(value, argument_name):
    """Validate a command-line date argument."""
    value = str(value)

    try:
        datetime.strptime(value, "%Y%m%d")
    except ValueError as exc:
        raise ValueError(
            f"Invalid value for {argument_name}: '{value}'. "
            "Expected format: YYYYMMDD."
        ) from exc

    return value


def extract_seq_id_date(value):
    """Extract the first valid YYYYMMDD date found in a sequencing ID.

    Return "NA" when the sequencing ID does not contain a valid date.
    A date must be exactly eight consecutive digits and must be a valid
    calendar date.
    """
    value = str(value).strip()

    # Accept a sequencing ID that is already a valid YYYYMMDD date.
    try:
        datetime.strptime(value, "%Y%m%d")
        return value
    except ValueError:
        pass

    # Search for an eight-digit date embedded in the sequencing ID.
    candidates = re.findall(r"(?<!\d)\d{8}(?!\d)", value)

    for candidate in candidates:
        try:
            datetime.strptime(candidate, "%Y%m%d")
            return candidate
        except ValueError:
            continue

    return "NA"


def ensure_date_columns(df):
    """Add missing date columns to metadata."""
    df = df.copy()

    for column in ("Seq_ID", "Analyse_ID"):
        if column not in df.columns:
            df[column] = "NA"

    return df


def add_warning(
    warnings,
    warning_type,
    sample_id="",
    old_seq_id="",
    old_analyse_id="",
    message="",
):
    """Append one warning event."""
    warnings.append({
        "Type": warning_type,
        "ID": sample_id,
        "Old_Seq_ID": old_seq_id,
        "Old_Analyse_ID": old_analyse_id,
        "Message": message,
    })


def write_warnings(filepath, warnings):
    """Write warning events to a TSV file."""
    warning_df = pd.DataFrame(
        warnings,
        columns=WARNING_COLUMNS,
    )

    warning_df.to_csv(
        filepath,
        sep="\t",
        index=False,
    )


def get_metadata_columns(old_meta, new_meta):
    """Build the output metadata column order."""
    columns = ["ID"]

    if old_meta is not None:
        columns.extend(
            column
            for column in old_meta.columns
            if column != "ID"
        )

    columns.extend(
        column
        for column in new_meta.columns
        if column not in columns
    )

    for column in ("Seq_ID", "Analyse_ID"):
        if column not in columns:
            columns.append(column)

    return columns


def update_metadata(
    new_meta,
    old_meta,
    analyse_id,
    seq_id,
    warnings,
):
    """
    Update metadata and return the IDs accepted for profile replacement.

    If old metadata is missing:
        Copy all new metadata and initialize the date columns.

    If old metadata exists:
        Add new IDs.
        Replace existing IDs if their previous Seq_ID is missing
        or older than the current Seq_ID.
        Otherwise, preserve the previous metadata.

    Profile-file availability does not affect these decisions.
    """
    new_meta = ensure_date_columns(new_meta)

    # Assign the current sequencing and analysis identifiers to all new rows.
    # seq_id is "NA" when no valid date could be extracted.
    new_meta["Seq_ID"] = seq_id
    new_meta["Analyse_ID"] = analyse_id

    # Special case: no previous metadata.
    if old_meta is None:
        return new_meta.copy(), set(new_meta["ID"])

    old_meta = ensure_date_columns(old_meta)

    output_columns = get_metadata_columns(old_meta, new_meta)

    old_meta = old_meta.reindex(
        columns=output_columns,
        fill_value="NA",
    )

    new_meta = new_meta.reindex(
        columns=output_columns,
        fill_value="NA",
    )

    old_meta = old_meta.set_index("ID", drop=False)
    new_meta = new_meta.set_index("ID", drop=False)

    # Start with all previous metadata rows.
    metadata_rows = {
        sample_id: row.to_dict()
        for sample_id, row in old_meta.iterrows()
    }

    accepted_ids = set()

    # A missing current sequencing date cannot be compared with previous dates.
    current_seq_date = (
        datetime.strptime(seq_id, "%Y%m%d")
        if not is_missing(seq_id)
        else None
    )

    for sample_id, new_row in new_meta.iterrows():

        # Add IDs that do not exist in previous metadata.
        if sample_id not in old_meta.index:
            metadata_rows[sample_id] = new_row.to_dict()
            accepted_ids.add(sample_id)

            add_warning(
                warnings,
                warning_type="NEW_METADATA",
                sample_id=sample_id,
                message="New sample, missing from metadata",
            )

            continue

        old_row = old_meta.loc[sample_id]

        old_seq_id = old_row["Seq_ID"]
        old_analyse_id = old_row["Analyse_ID"]

        # A missing previous Seq_ID allows replacement,
        # regardless of whether Analyse_ID is populated.
        if is_missing(old_seq_id):
            should_replace = True

        elif current_seq_date is None:
            # Without a current date, preserve existing metadata with a date.
            should_replace = False

        else:
            previous_seq_date = validate_date(
                old_seq_id,
                "Seq_ID",
                sample_id,
            )

            should_replace = previous_seq_date < current_seq_date

        if should_replace:
            metadata_rows[sample_id] = new_row.to_dict()
            accepted_ids.add(sample_id)

            add_warning(
                warnings,
                warning_type="REPLACED_METADATA",
                sample_id=sample_id,
                old_seq_id=old_seq_id,
                old_analyse_id=old_analyse_id,
                message="Metadata replaced by a newer version",
            )

        # Otherwise, keep the previous metadata row unchanged.

    metadata_out = pd.DataFrame(
        list(metadata_rows.values()),
        columns=output_columns,
    )

    return metadata_out, accepted_ids


def get_profile_columns(old_df, new_df):
    """Build the output profile column order."""
    columns = ["ID"]

    if old_df is not None:
        columns.extend(
            column
            for column in old_df.columns
            if column != "ID"
        )

    columns.extend(
        column
        for column in new_df.columns
        if column not in columns
    )

    return columns


def normalize_profile_columns(df, columns):
    """Align profile columns and replace missing allele values with zero."""
    df = df.reindex(
        columns=columns,
        fill_value="0",
    ).copy()

    for column in columns[1:]:
        df[column] = df[column].replace("", "0")
        df[column] = df[column].fillna("0")

    return df


def merge_all_profiles(old_df, new_df):
    """
    Merge all new profiles with previous profiles.

    Every new profile replaces a previous profile with the same ID.
    IDs absent from the previous file are added.
    """
    if old_df is None:
        merged_df = new_df.copy()
        validate_unique_ids(merged_df, "merged cgMLST profiles")
        return merged_df

    output_columns = get_profile_columns(old_df, new_df)

    # Remove previous profiles that are present in the new file.
    old_df = old_df[
        ~old_df["ID"].isin(new_df["ID"])
    ].copy()

    old_df = normalize_profile_columns(old_df, output_columns)
    new_df = normalize_profile_columns(new_df, output_columns)

    merged_df = pd.concat(
        [old_df, new_df],
        ignore_index=True,
    )

    validate_unique_ids(merged_df, "merged cgMLST profiles")

    return merged_df


def merge_profiles(old_df, new_df, accepted_ids):
    """
    Merge profiles according to metadata decisions.

    Accepted IDs:
        Remove their previous profile and add their new profile.

    Other IDs:
        Preserve their previous profile without modification.
    """
    # Ensure every accepted metadata ID has a corresponding new profile.
    missing_profiles = accepted_ids - set(new_df["ID"])

    if missing_profiles:
        raise ValueError(
            "The following metadata IDs were accepted for replacement "
            "but are missing from the new cgMLST profile file: "
            f"{', '.join(sorted(missing_profiles))}"
        )

    if old_df is None:
        # No previous profile file is available.
        # Only profiles corresponding to accepted metadata IDs are added.
        profiles_out = new_df[
            new_df["ID"].isin(accepted_ids)
        ].copy()

        validate_unique_ids(
            profiles_out,
            "merged cgMLST profiles",
        )

        return profiles_out

    output_columns = get_profile_columns(old_df, new_df)

    # Remove previous profiles only for IDs accepted by metadata.
    old_df = old_df[
        ~old_df["ID"].isin(accepted_ids)
    ].copy()

    # Add new profiles only for IDs accepted by metadata.
    new_df = new_df[
        new_df["ID"].isin(accepted_ids)
    ].copy()

    old_df = normalize_profile_columns(old_df, output_columns)
    new_df = normalize_profile_columns(new_df, output_columns)

    merged_df = pd.concat(
        [old_df, new_df],
        ignore_index=True,
    )

    validate_unique_ids(merged_df, "merged cgMLST profiles")

    return merged_df


def record_replaced_profiles(old_df, new_df, warnings):
    """Record profile replacements when previous metadata is missing."""
    if old_df is None:
        return

    replaced_ids = (
        set(old_df["ID"])
        .intersection(set(new_df["ID"]))
    )

    for sample_id in sorted(replaced_ids):
        add_warning(
            warnings,
            warning_type="REPLACED_CGMLST",
            sample_id=sample_id,
            message=(
                "Previous cgMLST profile replaced because "
                "previous metadata is missing"
            ),
        )


def parse_arguments():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Merge cgMLST profiles and update metadata."
    )

    parser.add_argument(
        "--old-tsv",
        required=True,
        help="Previous cgMLST profile TSV file, or 'None'.",
    )

    parser.add_argument(
        "--new-tsv",
        required=True,
        help="New cgMLST profile TSV file.",
    )

    parser.add_argument(
        "--out-tsv",
        required=True,
        help="Output merged cgMLST profile TSV file.",
    )

    parser.add_argument(
        "--new-meta",
        required=True,
        help="New metadata TSV file.",
    )

    parser.add_argument(
        "--old-meta",
        required=True,
        help="Previous metadata TSV file, or 'None'.",
    )

    parser.add_argument(
        "--out-meta",
        required=True,
        help="Output metadata TSV file.",
    )

    parser.add_argument(
        "--analyse-id",
        required=True,
        help="Current analysis date in YYYYMMDD format.",
    )

    parser.add_argument(
        "--seq-id",
        required=True,
        help=(
            "Sequencing identifier. A valid YYYYMMDD date is extracted "
            "when present; otherwise Seq_ID is set to NA."
        ),
    )

    parser.add_argument(
        "--warning",
        required=True,
        help="Output warning TSV file.",
    )

    return parser.parse_args()


def main():
    """Run the cgMLST and metadata merging workflow."""
    args = parse_arguments()

    analyse_id = validate_date_argument(
        args.analyse_id,
        "--analyse-id",
    )

    # Extract a valid date from --seq-id, or use "NA" if none is found.
    # Unlike --analyse-id, --seq-id does not have to be a date by itself.
    seq_id = extract_seq_id_date(args.seq_id)

    old_tsv_missing = args.old_tsv.strip().lower() == "none"
    old_meta_missing = args.old_meta.strip().lower() == "none"

    warnings = []

    # Record missing previous files independently.
    if old_tsv_missing:
        add_warning(
            warnings,
            warning_type="MISSING_CGMLST",
            message="no previous cgMLST ChewBBACA file",
        )

    if old_meta_missing:
        add_warning(
            warnings,
            warning_type="MISSING_METADATA",
            message="no previous cgMLST Metadata file",
        )

    # Read new input files.
    new_meta = read_metadata(args.new_meta)
    new_profiles = read_profiles(args.new_tsv)

    # Read previous metadata when available.
    old_meta = None

    if not old_meta_missing:
        old_meta = ensure_date_columns(read_metadata(args.old_meta))

    # Read previous profiles when available.
    old_profiles = None

    if not old_tsv_missing:
        old_profiles = read_profiles(args.old_tsv)

    # Update metadata independently of previous profile availability.
    metadata_out, accepted_ids = update_metadata(
        new_meta=new_meta,
        old_meta=old_meta,
        analyse_id=analyse_id,
        seq_id=seq_id,
        warnings=warnings,
    )

    # Build the output cgMLST profile file.
    if old_meta_missing:
        # No previous metadata:
        # Merge every new profile and replace duplicate IDs.
        record_replaced_profiles(
            old_df=old_profiles,
            new_df=new_profiles,
            warnings=warnings,
        )

        profiles_out = merge_all_profiles(
            old_df=old_profiles,
            new_df=new_profiles,
        )

    else:
        # Previous metadata exists:
        # Apply exactly the same accepted IDs to the profile file.
        profiles_out = merge_profiles(
            old_df=old_profiles,
            new_df=new_profiles,
            accepted_ids=accepted_ids,
        )

    # Final uniqueness checks before writing output files.
    validate_unique_ids(metadata_out, "output metadata")
    validate_unique_ids(profiles_out, "output cgMLST profiles")

    # Write output metadata.
    metadata_out.to_csv(
        args.out_meta,
        sep="\t",
        index=False,
        na_rep="NA",
    )

    # Write output cgMLST profiles.
    profiles_out.to_csv(
        args.out_tsv,
        sep="\t",
        index=False,
        na_rep="0",
    )

    # Write warning events.
    write_warnings(
        args.warning,
        warnings,
    )


if __name__ == "__main__":
    main()
