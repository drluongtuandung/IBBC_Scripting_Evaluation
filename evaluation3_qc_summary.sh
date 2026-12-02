#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# IBBC Evaluation 3
# Automated quality-control summary and comparison
# Extract metrics from Trimmomatic logs and FastQC reports.
# ============================================================

# Locate the project independently of the working directory.
PROJECT="${PROJECT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

# Display instructions when no run IDs are provided.
if [[ $# -eq 0 || "${1:-}" == "--help" ]]; then
    echo "Usage: bash evaluation3_qc_summary.sh RUN_ID [RUN_ID ...]"
    echo
    echo "Compare one or more completed QC workflow runs."
    echo
    echo "Example:"
    echo "bash evaluation3_qc_summary.sh qc_trial_01 qc_trial_02"
    exit 0
fi

# Use Python standard-library modules to extract QC metrics.
# No additional Python packages are required.

python3 - "$PROJECT" "$@" <<'PY'
import csv
import re
import sys
import zipfile
from pathlib import Path

project = Path(sys.argv[1])
run_ids = sys.argv[2:]


# Read the configuration recorded during each workflow run.
def read_settings(path):
    settings = {}

    for line in path.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            settings[key] = value

    return settings


# Verify that all recorded workflow steps succeeded.
def check_status(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    if not rows:
        raise ValueError(f"Empty status file: {path}")

    for row in rows:
        if row["status"] != "OK" or row["exit_code"] != "0":
            raise ValueError(
                f"Unsuccessful workflow step: {row}"
            )


# Extract paired-end survival statistics from Trimmomatic.
def read_trimmomatic(path):
    text = path.read_text()

    pattern = (
        r"Input Read Pairs:\s*(\d+)"
        r".*?Both Surviving:\s*(\d+)"
        r".*?Forward Only Surviving:\s*(\d+)"
        r".*?Reverse Only Surviving:\s*(\d+)"
        r".*?Dropped:\s*(\d+)"
    )

    match = re.search(pattern, text, re.DOTALL)

    if not match:
        raise ValueError(f"No Trimmomatic summary: {path}")

    total, paired, forward, reverse, dropped = map(
        int, match.groups()
    )

    if total != paired + forward + reverse + dropped:
        raise ValueError(f"Inconsistent read counts: {path}")

    return total, paired, forward, reverse, dropped


# Read Basic Statistics and QC module status from FastQC ZIP.
def read_fastqc(path):
    with zipfile.ZipFile(path) as archive:

        names = [
            name for name in archive.namelist()
            if name.endswith("/fastqc_data.txt")
        ]

        if len(names) != 1:
            raise ValueError(f"Invalid FastQC archive: {path}")

        text = archive.read(names[0]).decode("utf-8")

    basic = {}
    modules = {}
    current = None

    for line in text.splitlines():

        if line == ">>END_MODULE":
            current = None

        elif line.startswith(">>"):
            parts = line[2:].split("\t")
            current = parts[0]

            if len(parts) > 1:
                modules[current] = parts[1]

        elif current == "Basic Statistics":
            if "\t" in line and not line.startswith("#"):
                key, value = line.split("\t", 1)
                basic[key] = value

    return basic, modules


# Store summary rows before writing the final table.
results = []

try:

    for run_id in run_ids:

        if not re.fullmatch(
            r"[A-Za-z0-9][A-Za-z0-9_.-]*", run_id
        ):
            raise ValueError(f"Invalid RUN_ID: {run_id}")

        result_dir = project / "4_results" / run_id
        log_dir = project / "6_logs" / run_id

        # Retrieve the parameters and original sample manifest.
        settings = read_settings(log_dir / "settings.txt")
        check_status(log_dir / "status.tsv")

        with (log_dir / "manifest.tsv").open() as handle:
            samples = list(
                csv.DictReader(handle, delimiter="\t")
            )

        if not samples:
            raise ValueError(f"No samples in run: {run_id}")

        # Summarize every sample in the selected run.
        for sample in samples:

            sample_id = sample["sample_id"]

            total, paired, forward, reverse, dropped = (
                read_trimmomatic(
                    log_dir /
                    f"{sample_id}.trimmomatic.stderr.log"
                )
            )

            retention = (
                f"{100 * paired / total:.2f}"
                if total else "NA"
            )

            # Retrieve raw and trimmed QC information.
            raw_r1, raw_modules_r1 = read_fastqc(
                result_dir / "raw_fastqc" /
                f"{sample_id}_raw_R1_fastqc.zip"
            )

            raw_r2, raw_modules_r2 = read_fastqc(
                result_dir / "raw_fastqc" /
                f"{sample_id}_raw_R2_fastqc.zip"
            )

            trim_r1, trim_modules_r1 = read_fastqc(
                result_dir / "trimmed_fastqc" /
                f"{sample_id}_R1_paired_fastqc.zip"
            )

            trim_r2, trim_modules_r2 = read_fastqc(
                result_dir / "trimmed_fastqc" /
                f"{sample_id}_R2_paired_fastqc.zip"
            )

            # Cross-check Trimmomatic and FastQC read counts.
            if (
                int(raw_r1["Total Sequences"]) != total
                or int(raw_r2["Total Sequences"]) != total
                or int(trim_r1["Total Sequences"]) != paired
                or int(trim_r2["Total Sequences"]) != paired
            ):
                raise ValueError(
                    f"Read-count mismatch: {run_id}/{sample_id}"
                )

            results.append([
                run_id,
                sample_id,
                settings["threads"],
                settings["window"],
                settings["quality"],
                settings["min_length"],
                total,
                paired,
                forward,
                reverse,
                dropped,
                retention,
                raw_r1["Sequence length"],
                raw_r2["Sequence length"],
                trim_r1["Sequence length"],
                trim_r2["Sequence length"],
                raw_modules_r1.get(
                    "Per base sequence quality", "NA"
                ),
                raw_modules_r2.get(
                    "Per base sequence quality", "NA"
                ),
                trim_modules_r1.get(
                    "Per base sequence quality", "NA"
                ),
                trim_modules_r2.get(
                    "Per base sequence quality", "NA"
                ),
                raw_modules_r1.get("Adapter Content", "NA"),
                raw_modules_r2.get("Adapter Content", "NA"),
                trim_modules_r1.get("Adapter Content", "NA"),
                trim_modules_r2.get("Adapter Content", "NA")
            ])

except (
    OSError, ValueError, KeyError, zipfile.BadZipFile
) as error:
    sys.exit(f"ERROR: {error}")


# Export a tab-separated table for downstream analysis.
writer = csv.writer(
    sys.stdout,
    delimiter="\t",
    lineterminator="\n"
)

writer.writerow([
    "run_id",
    "sample_id",
    "threads",
    "window",
    "quality",
    "min_length",
    "input_pairs",
    "surviving_pairs",
    "forward_only",
    "reverse_only",
    "dropped_pairs",
    "paired_retention_pct",
    "raw_length_R1",
    "raw_length_R2",
    "trimmed_length_R1",
    "trimmed_length_R2",
    "raw_quality_R1",
    "raw_quality_R2",
    "trimmed_quality_R1",
    "trimmed_quality_R2",
    "raw_adapter_R1",
    "raw_adapter_R2",
    "trimmed_adapter_R1",
    "trimmed_adapter_R2"
])

writer.writerows(results)
PY
