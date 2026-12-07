#!/usr/bin/env python3

"""
strain_comparison_summary_html.py

Generate one HTML report per Comparison from a Summary directory.

Expected input structure:

Summary/
├── Metadata_<suffix>.tsv
└── <comparison>/
    ├── core.txt
    ├── core_coverage.txt
    ├── Summary_variants.tsv
    ├── distances-w-recomb.stats.txt
    └── distances-w-recomb.tsv

The software/settings file is embedded in every generated report.
"""

import argparse
import re
from datetime import datetime
from io import StringIO
from pathlib import Path

import pandas as pd
from jinja2 import BaseLoader, Environment


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Metadata columns displayed in the report, in the requested order.
METADATA_COLUMNS = [
    "ID",
    "ST",
    "Origin",
    "Year",
    "Comparison",
    "READS_1",
    "READS_2",
    "FASTA",
]

# File names expected in each Comparison directory.
INPUT_FILES = {
    "core": "core.txt",
    "coverage": "core_coverage.txt",
    "variants": "Summary_variants.tsv",
    "distances": "distances-w-recomb.tsv",
    "statistics": "distances-w-recomb.stats.txt",
}

# Values interpreted as missing.
MISSING_VALUES = {
    "",
    "na",
    "nan",
    "none",
    "null",
    "n/a",
    "<na>",
}


# ---------------------------------------------------------------------------
# HTML template
# ---------------------------------------------------------------------------

HTML_TEMPLATE = r"""
<!DOCTYPE html>
<html lang="en">

<head>
<meta charset="UTF-8">

<title>Strain comparison report - {{ comparison }}</title>

<style>

body {
    font-family: system-ui, -apple-system, "Segoe UI", Roboto, Arial, sans-serif;
    color: #263238;
    margin: 0;
    background: #FFFFFF;
}

.titlebar {
    background: #263238;
    color: white;
    padding: 15px;
}

.report-title {
    font-size: 22px;
    font-weight: bold;
}

.report-subtitle {
    font-size: 13px;
    font-weight: bold;
    margin-top: 4px;
    margin-bottom: 4px;
    padding-left: calc(48px - 15px);
    color: white;
}

.report-subtitle a {
    color: white;
    text-decoration: underline;
}

.container {
    padding: 20px;
}

.section {
    margin-top: 35px;
}

h2 {
    color: #37474F;
    border-bottom: 2px solid #CFD8DC;
    padding-bottom: 5px;
}

h3 {
    color: #455A64;
    margin-top: 25px;
}

h4 {
    color: #546E7A;
    margin-top: 20px;
    margin-bottom: 8px;
}

.info-block {
    margin-top: 15px;
    margin-bottom: 20px;
    font-size: 13px;
    line-height: 1.5;
}

.info-block a {
    color: #3949AB;
    font-weight: bold;
}

.toc {
    background: #ECEFF1;
    border: 1px solid #CFD8DC;
    padding: 15px;
    margin-bottom: 25px;
}

.toc ul {
    margin-top: 5px;
}

.toc a {
    color: #37474F;
    text-decoration: none;
}

.toc a:hover {
    text-decoration: underline;
}

.table-description {
    margin: 10px 0;
    font-size: 13px;
    color: #607D8B;
    line-height: 1.45;
}

.table-wrapper {
    width: 100%;
    margin-bottom: 20px;
}

.table-controls {
    width: 100%;
}

.table-scroll {
    overflow-x: auto;
    max-height: 600px;
    overflow-y: auto;
}

table {
    border-collapse: collapse;
    min-width: max-content;
    width: 100%;
    margin-top: 5px;
    margin-bottom: 10px;
}

th, td {
    border: 1px solid #CFD8DC;
    padding: 6px;
    font-size: 13px;
    white-space: nowrap;
}

th {
    position: sticky;
    top: 0;
    z-index: 2;
    background: #455A64;
    color: white;
    text-align: left;
}

td.zero-value {
    background-color: #E0E0E0;
}

tr:hover td {
    background-color: #DFE1F2;
}

tr:hover td:first-child {
    background-color: #D5D8F0;
}

table th:first-child,
table td:first-child {
    position: sticky;
    left: 0;
    z-index: 1;
    background: white;
}

table th:first-child {
    top: 0;
    left: 0;
    z-index: 3;
    background: #455A64;
}

pre {
    white-space: pre-wrap;
    word-wrap: break-word;
    background: #F5F5F5;
    border: 1px solid #CFD8DC;
    padding: 12px;
    border-radius: 4px;
    overflow-x: auto;
    font-size: 13px;
}

.missing {
    color: #757575;
    font-style: italic;
    margin: 10px 0;
    font-size: 13px;
}

.highlight {
    color: #C00000;
    font-weight: bold;
}

.hidden {
    display: none;
}

#settings {
    margin-left: 87px;
}

button {
    color: white;
    background-color: #546E7A;
    font-weight: 500;
    border-radius: 8px;
    font-size: 12px;
    line-height: 20px;
    min-width: 60px;
    height: 26px;
    padding: 3px 10px;
    cursor: pointer;
    text-align: center;
    margin-bottom: 6px;
    border: none;
}

button:hover {
    background-color: #37474F;
}

button.copy-button {
    margin-bottom: 6px;
}

button.show-button {
    margin-left: 43px;
}

hr {
    border: none;
    border-top: 1px solid #E5E5E5;
    margin: 35px 0;
}

.search-controls {
    display: flex;
    gap: 10px;
    margin-bottom: 10px;
}

.search-controls input {
    padding: 7px 10px;
    border: 1px solid #CFD8DC;
    border-radius: 5px;
    font-size: 13px;
    width: 220px;
}

.search-controls input:focus {
    outline: none;
    border-color: #546E7A;
}

</style>

<script>

/*
 * Toggle the visibility of the software/settings section.
 */
function toggleSettings(button) {
    const settings = document.getElementById("settings");

    settings.classList.toggle("hidden");

    button.innerText = settings.classList.contains("hidden")
        ? "Show"
        : "Hide";
}


/*
 * Convert a table to tab-separated text.
 */
function tableToText(table) {
    return Array.from(table.rows)
        .map(row =>
            Array.from(row.cells)
                .map(cell => cell.innerText.trim())
                .join("\t")
        )
        .join("\n");
}


/*
 * Copy the data contained in one result block.
 *
 * Tables are copied as TSV.
 * Preformatted text is copied without modification.
 * Text-only results are copied as plain text.
 */
async function copySection(button) {
    const block = button.closest(".result-block");

    if (!block) {
        console.error("Result block not found.");
        return;
    }

    const elements = block.querySelectorAll(
        ".copy-target table, .copy-target pre, .copy-target .copy-text"
    );

    const content = Array.from(elements)
        .map(element => {
            if (element.tagName === "TABLE") {
                return tableToText(element);
            }

            return element.innerText.trim();
        })
        .filter(text => text !== "")
        .join("\n\n");

    if (!content) {
        console.error("No result content found.");
        return;
    }

    try {
        await navigator.clipboard.writeText(content);

        const originalText = button.innerText;
        button.innerText = "Copied";

        setTimeout(() => {
            button.innerText = originalText;
        }, 1500);

    } catch (error) {
        console.error("Failed to copy section:", error);
        button.innerText = "Error";
    }
}

/*
 * Filter a table by its first column and, optionally, its second column.
 */
function filterTable(tableId, searchFirstId, searchSecondId = null) {
    const table = document.getElementById(tableId);
    const firstInput = document.getElementById(searchFirstId);
    const secondInput = searchSecondId
        ? document.getElementById(searchSecondId)
        : null;

    if (!table || !firstInput || (searchSecondId && !secondInput)) {
        return;
    }

    const searchFirst = firstInput.value.trim().toLowerCase();
    const searchSecond = secondInput
        ? secondInput.value.trim().toLowerCase()
        : "";

    const rows = table.querySelectorAll("tbody tr");

    rows.forEach(row => {
        const firstValue = row.cells[0]
            ? row.cells[0].innerText.trim().toLowerCase()
            : "";
        const secondValue = secondInput && row.cells[1]
            ? row.cells[1].innerText.trim().toLowerCase()
            : "";

        const matchFirst = firstValue.includes(searchFirst);
        const matchSecond = !secondInput || secondValue.includes(searchSecond);

        row.style.display = matchFirst && matchSecond ? "" : "none";
    });
}

</script>

</head>

<body>

<div class="titlebar">

    <div class="report-title">
        Strain Comparison Report - {{ comparison }}
    </div>

    {% if github_url %}
    <div class="report-subtitle">
        <a href="{{ github_url }}" target="_blank">
            Strain Comparison pipeline
        </a>
    </div>
    {% endif %}

</div>


<div class="container">

<!-- Report introduction -->
<div class="info-block">

    <div>{{ date }}</div>

    <div>
        This report summarizes the SNP comparison results for the
        samples assigned to comparison <strong>{{ comparison }}</strong>.
        SNP calling and core genome analysis are based on Snippy and
        Snippy-core outputs, together with pipeline-generated summary files.
    </div>
    <br>
    <div>
        <a href="https://cohesive.izs.it/spread/">Link to SPREAD</a> for an interactive view of the MLST results; 
        drag and drop Newick trees (.nwk) and metadata onto it to view them. 
    </div>

</div>


<hr>


<!-- Table of contents -->
<div class="toc">

    <strong>Table of contents</strong>

    <ul>
        <li><a href="#Samples">Sample overview</a></li>
        <li><a href="#SNP">SNP comparison</a></li>
        <li><a href="#Coverage">Core genome coverage</a></li>
        <li><a href="#Variants">Variant summary</a></li>
        <li><a href="#Distances">Recombination-filtered distances</a></li>
        <li><a href="#Statistics">Pairwise SNP statistics</a></li>
        <li><a href="#Settings">Analysis settings</a></li>
    </ul>

</div>


<!-- Sample overview -->
<div class="section" id="Samples">

<h2>Sample overview</h2>

<div class="table-description">
    This table lists the samples included in this comparison.
    Sequencing file columns indicate whether the corresponding input
    path was provided in the metadata. They do not verify file existence.
    <strong>Missing</strong> indicates an empty or missing metadata value.
</div>

{% if metadata %}

<div class="result-block">

    <div class="table-controls">
        <button class="copy-button" onclick="copySection(this)">Copy</button>
    </div>

    <div class="copy-target">

        <div class="search-controls">
            <input
                type="text"
                id="search-sample-overview"
                placeholder="Search column 1..."
                oninput="filterTable('sample-overview-table', 'search-sample-overview')"
            >
        </div>

        <div class="table-scroll">

            <table id="sample-overview-table">

                <thead>
                    <tr>
                        {% for column in metadata_columns %}
                        <th>{{ column }}</th>
                        {% endfor %}
                    </tr>
                </thead>

                <tbody>
                    {% for row in metadata %}
                    <tr>
                        {% for column in metadata_columns %}
                        <td>
                            {% if column in ["READS_1", "READS_2", "FASTA"] %}
                                {% if row[column] == "Found" %}
                                    Found
                                {% else %}
                                    <span class="highlight">Missing</span>
                                {% endif %}
                            {% else %}
                                {{ row[column] }}
                            {% endif %}
                        </td>
                        {% endfor %}
                    </tr>
                    {% endfor %}
                </tbody>
            </table>

        </div>

    </div>

</div>

{% else %}

<div class="missing">No samples found for this comparison.</div>

{% endif %}

</div>


<hr>


<!-- SNP comparison overview -->
<div class="section" id="SNP">

<h2>SNP comparison</h2>

<div class="table-description">
    This section describes the dataset used for the SNP comparison.
    The reference identifier is extracted from
    distances-w-recomb.stats.txt. The sample count corresponds
    to the number of metadata entries assigned to this comparison.
</div>

<div class="result-block">

    <div class="copy-target">

        <p class="copy-text">
            <strong>Reference:</strong> {{ reference_id }}
        </p>

        <p class="copy-text">
            <strong>Number of samples:</strong> {{ sample_count }}
        </p>

    </div>

</div>

</div>


<hr>


<!-- Core genome coverage -->
<div class="section" id="Coverage">

<h2>Core genome coverage</h2>

<div class="table-description">
    This table reports the core genome coverage calculated by Snippy-core.
    It describes the positions retained in the shared core genome across
    the samples. Interpret the values in relation to the number of samples
    and the reference genome used for the comparison.
</div>

{% if coverage %}

<div class="result-block">

    <div class="table-controls">
        <button class="copy-button" onclick="copySection(this)">Copy</button>
    </div>

    <div class="search-controls">
        <input
            type="text"
            id="search-coverage"
            placeholder="Search column 1..."
            oninput="filterTable('coverage-table', 'search-coverage')"
        >
    </div>

    <div class="copy-target table-scroll">

        <table id="coverage-table">
            <thead>
                <tr>
                    {% for column in coverage.columns %}
                    <th>{{ column }}</th>
                    {% endfor %}
                </tr>
            </thead>

            <tbody>
                {% for row in coverage.rows %}
                <tr>
                    {% for column in coverage.columns %}
                    <td>{{ row[column] }}</td>
                    {% endfor %}
                </tr>
                {% endfor %}
            </tbody>
        </table>

    </div>

</div>

{% else %}

<div class="missing">core_coverage.txt: Not available.</div>

{% endif %}

</div>


<hr>


<!-- Variant summary -->
<div class="section" id="Variants">

<h2>Variant summary</h2>

<div class="table-description">
    This table summarizes the variants detected during the comparison.
    Each row and column follows the structure of
    <strong>Summary_variants.tsv</strong>. Values should be interpreted
    according to the variant categories and annotations provided by the
    source file.
</div>

{% if variants %}

<div class="result-block">

    <div class="table-controls">
        <button class="copy-button" onclick="copySection(this)">Copy</button>
    </div>

    <div class="search-controls">
        <input
            type="text"
            id="search-variants"
            placeholder="Search column 1..."
            oninput="filterTable('variants-table', 'search-variants')"
        >
    </div>

    <div class="copy-target table-scroll">

        <table id="variants-table">
            <thead>
                <tr>
                    {% for column in variants.columns %}
                    <th>{{ column }}</th>
                    {% endfor %}
                </tr>
            </thead>

            <tbody>
                {% for row in variants.rows %}
                <tr>
                    {% for column in variants.columns %}
                    <td>{{ row[column] }}</td>
                    {% endfor %}
                </tr>
                {% endfor %}
            </tbody>
        </table>

    </div>

</div>

{% else %}

<div class="missing">Summary_variants.tsv: Not available.</div>

{% endif %}

</div>


<hr>


<!-- Recombination-filtered distances -->
<div class="section" id="Distances">

<h2>Recombination-filtered distances</h2>

<div class="table-description">
    This table contains pairwise SNP distances after recombination filtering.
    Each value represents the number of retained SNP differences between
    two samples. Lower values indicate greater genetic similarity.
    Interpret distances in the context of the dataset and the analysis
    parameters.
</div>

{% if distances %}

<div class="result-block">

    <div class="table-controls">
        <button class="copy-button" onclick="copySection(this)">Copy</button>
    </div>

    <div class="search-controls">
        <input
            type="text"
            id="search-distances"
            placeholder="Search column 1..."
            oninput="filterTable('distances-table', 'search-distances')"
        >
    </div>

    <div class="copy-target table-scroll">

        <table id="distances-table">
            <thead>
                <tr>
                    {% for column in distances.columns %}
                    <th>{{ column }}</th>
                    {% endfor %}
                </tr>
            </thead>

            <tbody>
                {% for row in distances.rows %}
                <tr>
                    {% for column in distances.columns %}
                    <td class="{% if row[column]|string|trim == '0' %}zero-value{% endif %}">
                        {{ row[column] }}
                    </td>
                    {% endfor %}
                </tr>
                {% endfor %}
            </tbody>
        </table>

    </div>

</div>

{% else %}

<div class="missing">distances-w-recomb.tsv: Not available.</div>

{% endif %}

</div>


<hr>


<!-- Pairwise SNP statistics -->
<div class="section" id="Statistics">

<h2>Pairwise SNP statistics</h2>

<h3>Global statistics</h3>

<div class="table-description">
    These statistics summarize the pairwise SNP comparison across the
    complete dataset. They provide global indicators of the comparison
    results and should be interpreted alongside the sample-level distances.
</div>

{% if global_statistics %}

<div class="result-block">

    <div class="table-controls">
        <button class="copy-button" onclick="copySection(this)">Copy</button>
    </div>

    <div class="copy-target">
        <pre>{{ global_statistics }}</pre>
    </div>

</div>

{% else %}

<div class="missing">
    GLOBAL PAIRWISE STATISTICS: Not available.
</div>

{% endif %}


<h3>Pairwise SNP details</h3>

<div class="table-description">
    This table contains detailed pairwise SNP statistics extracted from
    the PAIRWISE SNP DETAILS section.
    Each row describes a sample pair. Compare these values with the
    recombination-filtered distance matrix to assess pairwise differences.
</div>

{% if pairwise_details %}

<div class="result-block">

    <div class="table-controls">
        <button class="copy-button" onclick="copySection(this)">Copy</button>
    </div>

    <div class="search-controls">
        <input
            type="text"
            id="search-pairwise-column-1"
            placeholder="Search column 1..."
            oninput="filterTable('pairwise-table', 'search-pairwise-column-1', 'search-pairwise-column-2')"
        >

        <input
            type="text"
            id="search-pairwise-column-2"
            placeholder="Search column 2..."
            oninput="filterTable('pairwise-table', 'search-pairwise-column-1', 'search-pairwise-column-2')"
        >
    </div>

    <div class="copy-target table-scroll">

        <table id="pairwise-table">
            <thead>
                <tr>
                    {% for column in pairwise_details.columns %}
                    <th>{{ column }}</th>
                    {% endfor %}
                </tr>
            </thead>

            <tbody>
                {% for row in pairwise_details.rows %}
                <tr>
                    {% for column in pairwise_details.columns %}
                    <td>{{ row[column] }}</td>
                    {% endfor %}
                </tr>
                {% endfor %}
            </tbody>
        </table>

    </div>

</div>

{% else %}

<div class="missing">
    PAIRWISE SNP DETAILS: Not available.
</div>

{% endif %}

</div>


<hr>


<!-- Software and parameters -->
<div class="section" id="Settings">

<h2>Settings - Traceability of software and parameters</h2>

<div class="table-description">
    Software versions, parameters and execution settings used for this
    analysis are provided below for traceability and reproducibility.
</div>

<button class="show-button" onclick="toggleSettings(this)">Show</button>

<pre id="settings" class="hidden">{{ software_text }}</pre>

</div>


</div>

</body>
</html>
"""


# ---------------------------------------------------------------------------
# Command-line arguments
# ---------------------------------------------------------------------------

def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Generate one HTML strain comparison report per Comparison."
        )
    )

    parser.add_argument(
        "-i",
        "--input-dir",
        required=True,
        help="Input Summary directory.",
    )

    parser.add_argument(
        "-o",
        "--output-dir",
        required=True,
        help="Output directory.",
    )

    parser.add_argument(
        "--software",
        required=True,
        help="Software/settings file embedded in each report.",
    )

    return parser.parse_args()


# ---------------------------------------------------------------------------
# Generic file helpers
# ---------------------------------------------------------------------------

def is_missing(value):
    """Return True if a value represents missing information."""
    if pd.isna(value):
        return True

    return str(value).strip().lower() in MISSING_VALUES


def clean_value(value):
    """Convert a value to a clean string."""
    if is_missing(value):
        return ""

    return str(value).strip()


def read_text_file(path):
    """Read a text file, with a fallback encoding."""
    path = Path(path)

    if not path.is_file():
        return None

    try:
        return path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        return path.read_text(encoding="latin-1")
    except OSError:
        return None


def dataframe_to_payload(dataframe):
    """Convert a DataFrame into a structure usable by Jinja2."""
    dataframe = dataframe.fillna("")

    # Keep column labels and row identifiers consistently trimmed.
    dataframe.columns = [str(column).strip() for column in dataframe.columns]
    if len(dataframe.columns) > 0:
        dataframe.iloc[:, 0] = dataframe.iloc[:, 0].map(clean_value)

    columns = list(dataframe.columns)

    rows = [
        {
            column: clean_value(row[column])
            for column in columns
        }
        for _, row in dataframe.iterrows()
    ]

    return {
        "columns": columns,
        "rows": rows,
    }


def read_table_file(path, separator=None):
    """
    Read a delimited or whitespace-separated table.

    Separator detection is used for text files whose delimiter is unknown.
    """
    path = Path(path)

    if not path.is_file():
        return None

    try:
        if separator is None:
            dataframe = pd.read_csv(
                path,
                sep=None,
                engine="python",
                dtype=str,
                comment=None,
            )
        else:
            dataframe = pd.read_csv(
                path,
                sep=separator,
                dtype=str,
            )

        return dataframe_to_payload(dataframe)

    except Exception:
        return None


# ---------------------------------------------------------------------------
# Metadata
# ---------------------------------------------------------------------------

def prepare_metadata(metadata_df, comparison):
    """
    Filter metadata for one Comparison.

    Sequencing file paths are converted to Found/Missing indicators.
    """
    comparison_df = metadata_df[
        metadata_df["Comparison"].astype(str).str.strip()
        == str(comparison).strip()
    ].copy()

    # Keep only the requested metadata columns.
    comparison_df = comparison_df[METADATA_COLUMNS].copy()

    # Replace sequencing paths with availability indicators.
    for column in ["READS_1", "READS_2", "FASTA"]:
        comparison_df[column] = comparison_df[column].apply(
            lambda value: (
                "Missing"
                if is_missing(value)
                else "Found"
            )
        )

    comparison_df = comparison_df.fillna("")

    return dataframe_to_payload(comparison_df)


def read_metadata(summary_dir):
    """Locate and read the metadata file."""

    metadata_files = sorted(
        summary_dir.glob("Metadata_*.tsv")
    )

    if not metadata_files:
        raise SystemExit(
            f"No Metadata_*.tsv file found in {summary_dir}"
        )

    if len(metadata_files) > 1:
        raise SystemExit(
            f"Multiple Metadata_*.tsv files found in {summary_dir}: "
            + ", ".join(str(path) for path in metadata_files)
        )

    metadata_file = metadata_files[0]

    try:
        metadata_df = pd.read_csv(
            metadata_file,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
    except Exception as exc:
        raise SystemExit(
            f"Unable to read metadata file {metadata_file}: {exc}"
        ) from exc

    # Validate required metadata columns.
    missing_columns = (
        set(METADATA_COLUMNS)
        - set(metadata_df.columns)
    )

    if missing_columns:
        raise SystemExit(
            "Missing required metadata columns: "
            + ", ".join(sorted(missing_columns))
        )

    return metadata_df, metadata_file


# ---------------------------------------------------------------------------
# Reference identifier
# ---------------------------------------------------------------------------

def extract_reference_id(statistics_text):
    """
    Extract the reference identifier from distances-w-recomb.stats.txt.

    The reference is stored on a tab-separated line starting with
    "reference".
    """
    if not statistics_text:
        return "Not available"

    for line in statistics_text.splitlines():
        fields = line.split("\t", maxsplit=1)

        if len(fields) == 2 and fields[0].strip().lower() == "reference":
            reference = fields[1].strip()

            if reference:
                return reference

    return "Not available"


# ---------------------------------------------------------------------------
# Pairwise statistics parsing
# ---------------------------------------------------------------------------

def extract_statistics_sections(statistics_text):
    """
    Extract global statistics and pairwise SNP details.

    GLOBAL PAIRWISE STATISTICS:
        Extract content until the next section starting with '#'.

    PAIRWISE SNP DETAILS:
        Extract content from its section header until the end of the file.
    """
    if not statistics_text:
        return None, None

    lines = statistics_text.splitlines()

    global_lines = []
    pairwise_lines = []

    global_start = None
    pairwise_start = None

    for index, line in enumerate(lines):
        normalized = line.strip().upper()

        if normalized.startswith("# GLOBAL PAIRWISE STATISTICS"):
            global_start = index + 1

        elif normalized.startswith("# PAIRWISE SNP DETAILS"):
            pairwise_start = index + 1
            break

    # Extract global statistics until the next section header.
    if global_start is not None:
        for line in lines[global_start:]:
            if line.strip().startswith("#"):
                break

            global_lines.append(line)

    # Extract pairwise details until the end of the file.
    if pairwise_start is not None:
        pairwise_lines = lines[pairwise_start:]

    global_text = "\n".join(global_lines).strip()
    pairwise_text = "\n".join(pairwise_lines).strip()

    return (
        global_text if global_text else None,
        pairwise_text if pairwise_text else None,
    )


def parse_pairwise_table(table_text):
    """
    Parse the PAIRWISE SNP DETAILS section as a table.

    Tab-separated input is preferred when present.
    Otherwise, whitespace separation is used.
    """
    if not table_text:
        return None

    # Remove empty lines and leading comment markers.
    lines = []

    for line in table_text.splitlines():
        line = line.strip()

        if not line:
            continue

        line = re.sub(r"^#+\s*", "", line)
        lines.append(line)

    if not lines:
        return None

    cleaned_text = "\n".join(lines)

    try:
        if "\t" in cleaned_text:
            dataframe = pd.read_csv(
                StringIO(cleaned_text),
                sep="\t",
                dtype=str,
            )
        else:
            dataframe = pd.read_csv(
                StringIO(cleaned_text),
                sep=r"\s+",
                engine="python",
                dtype=str,
            )

        if dataframe.empty:
            return None

        return dataframe_to_payload(dataframe)

    except Exception:
        return None


# ---------------------------------------------------------------------------
# Comparison data
# ---------------------------------------------------------------------------

def collect_comparison_data(comparison_dir):
    """Read all result files for one Comparison directory."""

    statistics_text = read_text_file(
        comparison_dir / INPUT_FILES["statistics"]
    )

    coverage = read_table_file(
        comparison_dir / INPUT_FILES["coverage"]
    )

    variants = read_table_file(
        comparison_dir / INPUT_FILES["variants"],
        separator="\t",
    )

    distances = read_table_file(
        comparison_dir / INPUT_FILES["distances"],
        separator="\t",
    )

    global_statistics, pairwise_text = extract_statistics_sections(
        statistics_text
    )

    pairwise_details = parse_pairwise_table(
        pairwise_text
    )

    return {
        "reference_id": extract_reference_id(statistics_text),
        "coverage": coverage,
        "variants": variants,
        "distances": distances,
        "global_statistics": global_statistics,
        "pairwise_details": pairwise_details,
    }


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def safe_filename(value):
    """Convert a Comparison value into a safe filename."""
    filename = str(value).strip()

    filename = re.sub(
        r"[^\w.-]+",
        "_",
        filename,
        flags=re.UNICODE,
    )

    filename = filename.strip("._")

    return filename or "unknown"


def read_software_file(path):
    """Read the software/settings file for report traceability."""
    software_path = Path(path)

    if not software_path.is_file():
        raise SystemExit(
            f"Software/settings file does not exist: {software_path}"
        )

    try:
        return software_path.read_text(encoding="utf-8")

    except UnicodeDecodeError:
        return software_path.read_text(encoding="latin-1")

    except OSError as exc:
        raise SystemExit(
            f"Unable to read software/settings file: {exc}"
        ) from exc


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------

def generate_report(
    comparison,
    metadata_payload,
    comparison_data,
    software_text,
    output_dir,
):
    """Generate one HTML report for a Comparison."""

    github_url = "https://github.com/genepii/nextflow_pipeline_legio/tree/main/Pipeline_strain_comparison"

    environment = Environment(
        loader=BaseLoader(),
        autoescape=True,
    )

    template = environment.from_string(HTML_TEMPLATE)

    html = template.render(
        comparison=comparison,
        date=datetime.now().strftime("%A %d %B %Y, %H:%M:%S"),
        github_url=github_url,
        metadata_columns=METADATA_COLUMNS,
        metadata=metadata_payload["rows"],
        sample_count=len(metadata_payload["rows"]),
        reference_id=comparison_data["reference_id"],
        coverage=comparison_data["coverage"],
        variants=comparison_data["variants"],
        distances=comparison_data["distances"],
        global_statistics=comparison_data["global_statistics"],
        pairwise_details=comparison_data["pairwise_details"],
        software_text=software_text,
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    output_file = (
        output_dir
        / f"Summary_{safe_filename(comparison)}.html"
    )

    output_file.write_text(
        html,
        encoding="utf-8",
    )

    return output_file


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    """Run the report generation workflow."""

    args = parse_args()

    summary_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)

    # Validate the input directory.
    if not summary_dir.is_dir():
        raise SystemExit(
            f"Input directory does not exist: {summary_dir}"
        )

    # Load metadata and software settings once.
    metadata_df, metadata_file = read_metadata(summary_dir)

    software_text = read_software_file(
        args.software
    )

    print(f"Metadata file: {metadata_file}")

    # Collect unique Comparison values.
    comparisons = []

    for value in metadata_df["Comparison"]:
        comparison = str(value).strip()

        if is_missing(comparison):
            continue

        if comparison not in comparisons:
            comparisons.append(comparison)

    if not comparisons:
        raise SystemExit(
            "No valid Comparison value found in the metadata file."
        )

    generated_files = []

    # Generate one report for each Comparison.
    for comparison in comparisons:

        comparison_dir = summary_dir / comparison

        if not comparison_dir.is_dir():
            print(
                f"Warning: comparison directory not found: "
                f"{comparison_dir}"
            )

        # Filter metadata to the current Comparison.
        metadata_payload = prepare_metadata(
            metadata_df=metadata_df,
            comparison=comparison,
        )

        # Read comparison-specific result files.
        comparison_data = collect_comparison_data(
            comparison_dir
        )

        # Generate the HTML report.
        output_file = generate_report(
            comparison=comparison,
            metadata_payload=metadata_payload,
            comparison_data=comparison_data,
            software_text=software_text,
            output_dir=output_dir,
        )

        generated_files.append(output_file)

    # Print generated report paths.
    print(
        f"\nGenerated {len(generated_files)} report(s):"
    )

    for output_file in generated_files:
        print(f"  - {output_file}")


if __name__ == "__main__":
    main()
