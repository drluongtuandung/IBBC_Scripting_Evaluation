#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# IBBC Evaluation 2
# Automated paired-end FASTQ quality control and preprocessing
# FastQC, Trimmomatic and MultiQC
# ============================================================

# Project paths and configurable parameters
PROJECT="${PROJECT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
PROJECT="$(cd "$PROJECT" && pwd)"

MANIFEST="${MANIFEST:-$PROJECT/2_metadata/fastq_manifest.tsv}"

RESULTS_DIR="$PROJECT/4_results"
LOG_DIR="$PROJECT/6_logs"

RUN_ID="${RUN_ID:-qc_$(date +%Y%m%d_%H%M%S)_$$}"
THREADS="${THREADS:-2}"
QUALITY="${QUALITY:-20}"
MIN_LENGTH="${MIN_LENGTH:-50}"
WINDOW="${WINDOW:-4}"

CONDA_ROOT="${CONDA_ROOT:-$HOME/miniconda3}"
CONDA="$CONDA_ROOT/bin/conda"

# Select execution mode and analysis parameters

DRY_RUN=0

# Read a parameter while retaining its current value
# when the user presses Enter.
ask_value() {
    local label="$1"
    local default="$2"
    local value

    read -r -p "$label [$default]: " value || return 2
    printf '%s\n' "${value:-$default}"
}

# Interactive parameter selection
interactive_menu() {

    echo
    echo "=========================================="
    echo " IBBC Evaluation 2 - QC Pipeline"
    echo "=========================================="
    echo
    echo "Default/current parameters:"
    echo "  Threads:        $THREADS"
    echo "  Sliding window: $WINDOW"
    echo "  Quality:        $QUALITY"
    echo "  Minimum length: $MIN_LENGTH"
    echo
    echo "1) Run with default parameters"
    echo "2) Run with custom parameters"
    echo "3) Exit"
    echo

    read -r -p "Select an option [1]: " choice

    case "${choice:-1}" in

        1)
            echo "Using default/current parameters."
            ;;

        2)
            echo
            echo "Enter new parameters."
            echo "Press Enter to keep the displayed value."

            THREADS="$(ask_value "Threads" "$THREADS")"
            WINDOW="$(ask_value "Sliding window" "$WINDOW")"
            QUALITY="$(ask_value "Quality threshold" "$QUALITY")"
            MIN_LENGTH="$(ask_value "Minimum read length" "$MIN_LENGTH")"
            ;;

        3)
            echo "Exiting without processing data."
            exit 0
            ;;

        *)
            echo "Invalid option." >&2
            exit 2
            ;;

    esac

    RUN_ID="$(ask_value "Run ID" "$RUN_ID")"

    echo
    echo "Selected configuration:"
    echo "  Run ID:         $RUN_ID"
    echo "  Threads:        $THREADS"
    echo "  Sliding window: $WINDOW"
    echo "  Quality:        $QUALITY"
    echo "  Minimum length: $MIN_LENGTH"
    echo

    read -r -p "Start workflow? [y/N]: " confirm

    case "$confirm" in
        y|Y|yes|YES) ;;
        *)
            echo "Execution cancelled."
            exit 0
            ;;
    esac
}

# Support both interactive and automated execution.
(( $# <= 1 )) || {
    echo "Too many arguments." >&2
    exit 2
}

case "${1:-}" in
    ""|--interactive)
        interactive_menu
        ;;
    --batch)
        ;;
    --dry-run)
        DRY_RUN=1
        ;;
    --help|-h)
        echo "Usage: bash evaluation2_workflow.sh [OPTION]"
        echo
        echo "No option       Interactive parameter selection"
        echo "--interactive   Interactive parameter selection"
        echo "--batch         Run without interactive prompts"
        echo "--dry-run       Preview commands without processing"
        echo "--help          Display this help message"
        exit 0
        ;;
    *)
        echo "Unknown option: $1" >&2
        exit 2
        ;;
esac

# Validate configuration
[[ "$RUN_ID" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || {
    echo "Invalid RUN_ID" >&2
    exit 2
}

[[ "$THREADS" =~ ^[1-9][0-9]*$ &&
   "$QUALITY" =~ ^([0-9]|[1-3][0-9]|40)$ &&
   "$MIN_LENGTH" =~ ^[1-9][0-9]*$ &&
   "$WINDOW" =~ ^[1-9][0-9]*$ ]] || {
    echo "Invalid numeric parameters" >&2
    exit 2
}

[[ -x "$CONDA" ]] || {
    echo "Conda not found: $CONDA" >&2
    exit 1
}

# Locate installed software in existing Conda environments
find_tool_env() {
    local tool="$1"
    local env

    for env in "$CONDA_ROOT" "$CONDA_ROOT"/envs/*; do
        if [[ -x "$env/bin/$tool" ]]; then
            printf '%s\n' "$env"
            return 0
        fi
    done

    echo "Tool not found: $tool" >&2
    return 1
}

FASTQC_ENV="${FASTQC_ENV:-$(find_tool_env fastqc)}"
TRIM_ENV="${TRIM_ENV:-$(find_tool_env trimmomatic)}"
MULTIQC_ENV="${MULTIQC_ENV:-$(find_tool_env multiqc)}"

FASTQC=("$CONDA" run --no-capture-output -p "$FASTQC_ENV" fastqc)
TRIMMOMATIC=("$CONDA" run --no-capture-output -p "$TRIM_ENV" trimmomatic)
MULTIQC=("$CONDA" run --no-capture-output -p "$MULTIQC_ENV" multiqc)

# Locate the paired-end adapter reference
ADAPTERS="${ADAPTERS:-$(find -L "$TRIM_ENV/share" \
    -name 'TruSeq3-PE.fa' -type f -print -quit)}"

[[ -r "$ADAPTERS" ]] || {
    echo "Adapter reference not found" >&2
    exit 1
}

echo "FastQC environment: $FASTQC_ENV"
echo "Trimmomatic environment: $TRIM_ENV"
echo "MultiQC environment: $MULTIQC_ENV"
echo "Adapter reference: $ADAPTERS"

# Validate manifest structure
[[ -r "$MANIFEST" ]] || {
    echo "Manifest not found: $MANIFEST" >&2
    exit 1
}

awk -F '\t' '
    NR == 1 && $0 != "sample_id\tR1\tR2" {bad=1}
    NF != 3 || $1 == "" || $2 == "" || $3 == "" {bad=1}
    END {if (NR < 2 || bad) exit 1}
' "$MANIFEST" || {
    echo "Invalid manifest format" >&2
    exit 1
}

samples=()
r1_files=()
r2_files=()

declare -A seen

# Read and validate paired-end samples
{
    read -r header

    while IFS=$'\t' read -r sample r1 r2 ||
          [[ -n "$sample$r1$r2" ]]; do

        [[ "$sample" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || {
            echo "Invalid sample ID: $sample" >&2
            exit 1
        }

        [[ -z "${seen[$sample]+x}" ]] || {
            echo "Duplicate sample: $sample" >&2
            exit 1
        }

        seen["$sample"]=1

        # Resolve project-relative paths
        [[ "$r1" == /* ]] || r1="$PROJECT/$r1"
        [[ "$r2" == /* ]] || r2="$PROJECT/$r2"

        [[ -f "$r1" && -r "$r1" && -s "$r1" &&
           -f "$r2" && -r "$r2" && -s "$r2" ]] || {
            echo "Missing or empty FASTQ input: $sample" >&2
            exit 1
        }

        if [[ "$r1" -ef "$r2" ]]; then
            echo "R1 and R2 refer to the same file" >&2
            exit 1
        fi

        samples+=("$sample")
        r1_files+=("$r1")
        r2_files+=("$r2")

    done
} < "$MANIFEST"

(( ${#samples[@]} > 0 )) || exit 1

# Separate output directories for each analysis run
RUN_DIR="$RESULTS_DIR/$RUN_ID"
RUN_LOGS="$LOG_DIR/$RUN_ID"

if (( DRY_RUN == 0 )); then

    [[ ! -e "$RUN_DIR" && ! -e "$RUN_LOGS" ]] || {
        echo "RUN_ID already exists. Choose a new RUN_ID." >&2
        exit 1
    }

    mkdir "$RUN_DIR" "$RUN_LOGS"

    mkdir -p \
        "$RUN_DIR/inputs" \
        "$RUN_DIR/raw_fastqc" \
        "$RUN_DIR/trimmed_fastq" \
        "$RUN_DIR/trimmed_fastqc" \
        "$RUN_DIR/multiqc_raw" \
        "$RUN_DIR/multiqc_trimmed"

    printf 'sample_id\tstep\tstatus\texit_code\n' \
        > "$RUN_LOGS/status.tsv"

    # Preserve the input manifest and analysis settings
    cp "$MANIFEST" "$RUN_LOGS/manifest.tsv"

    {
        echo "run_id=$RUN_ID"
        echo "date=$(date -Iseconds)"
        echo "project=$PROJECT"
        echo "manifest=$MANIFEST"
        echo "threads=$THREADS"
        echo "quality=$QUALITY"
        echo "min_length=$MIN_LENGTH"
        echo "window=$WINDOW"
        echo "adapters=$ADAPTERS"
        echo "fastqc_env=$FASTQC_ENV"
        echo "trimmomatic_env=$TRIM_ENV"
        echo "multiqc_env=$MULTIQC_ENV"
    } > "$RUN_LOGS/settings.txt"

fi

# Execute commands and record their status
run_step() {

    local sample="$1"
    local step="$2"
    local code

    shift 2

    if (( DRY_RUN )); then
        printf 'DRY RUN [%s/%s]: ' "$sample" "$step"
        printf '%q ' "$@"
        printf '\n'
        return 0
    fi

    {
        printf '[%s] [%s/%s] ' "$(date -Iseconds)" "$sample" "$step"
        printf '%q ' "$@"
        printf '\n'
    } >> "$RUN_LOGS/commands.log"

    echo "Running: $sample / $step"

    if "$@" \
        > "$RUN_LOGS/${sample}.${step}.stdout.log" \
        2> "$RUN_LOGS/${sample}.${step}.stderr.log"
    then
        printf '%s\t%s\tOK\t0\n' "$sample" "$step" \
            >> "$RUN_LOGS/status.tsv"
    else
        code=$?

        printf '%s\t%s\tFAILED\t%s\n' "$sample" "$step" "$code" \
            >> "$RUN_LOGS/status.tsv"

        echo "Failed: $sample / $step (exit $code)" >&2
        echo "Check logs in: $RUN_LOGS" >&2

        return "$code"
    fi
}

# Record software versions
run_step software fastqc_version "${FASTQC[@]}" --version
run_step software trimmomatic_version "${TRIMMOMATIC[@]}" -version
run_step software multiqc_version "${MULTIQC[@]}" --version

# Process all samples automatically
for idx in "${!samples[@]}"; do

    sample="${samples[$idx]}"
    r1="${r1_files[$idx]}"
    r2="${r2_files[$idx]}"

    suffix1=""
    suffix2=""

    [[ "$r1" == *.gz ]] && suffix1=".gz"
    [[ "$r2" == *.gz ]] && suffix2=".gz"

    raw1="$RUN_DIR/inputs/${sample}_raw_R1.fastq${suffix1}"
    raw2="$RUN_DIR/inputs/${sample}_raw_R2.fastq${suffix2}"

    # Unique sample names without modifying original FASTQ files
    run_step "$sample" link_R1 ln -s "$r1" "$raw1"
    run_step "$sample" link_R2 ln -s "$r2" "$raw2"

    # Initial quality assessment
    run_step "$sample" fastqc_raw \
        "${FASTQC[@]}" \
        --threads "$THREADS" \
        --outdir "$RUN_DIR/raw_fastqc" \
        "$raw1" "$raw2"

    # Define paired and unpaired outputs
    p1="$RUN_DIR/trimmed_fastq/${sample}_R1_paired.fastq.gz"
    u1="$RUN_DIR/trimmed_fastq/${sample}_R1_unpaired.fastq.gz"
    p2="$RUN_DIR/trimmed_fastq/${sample}_R2_paired.fastq.gz"
    u2="$RUN_DIR/trimmed_fastq/${sample}_R2_unpaired.fastq.gz"

    # Adapter removal and quality trimming
    run_step "$sample" trimmomatic \
        "${TRIMMOMATIC[@]}" PE \
        -threads "$THREADS" \
        -phred33 \
        "$raw1" "$raw2" \
        "$p1" "$u1" "$p2" "$u2" \
        "ILLUMINACLIP:$ADAPTERS:2:30:10" \
        "SLIDINGWINDOW:$WINDOW:$QUALITY" \
        "MINLEN:$MIN_LENGTH"

    # Post-trimming quality assessment
    run_step "$sample" fastqc_trimmed \
        "${FASTQC[@]}" \
        --threads "$THREADS" \
        --outdir "$RUN_DIR/trimmed_fastqc" \
        "$p1" "$p2"

done

# Aggregate initial quality-control reports
run_step all multiqc_raw \
    "${MULTIQC[@]}" \
    "$RUN_DIR/raw_fastqc" \
    --outdir "$RUN_DIR/multiqc_raw" \
    --filename multiqc_report.html

# Aggregate post-trimming quality-control reports
run_step all multiqc_trimmed \
    "${MULTIQC[@]}" \
    "$RUN_DIR/trimmed_fastqc" \
    --outdir "$RUN_DIR/multiqc_trimmed" \
    --filename multiqc_report.html

printf '\nValidated %s sample(s). Dry-run=%s\n' \
    "${#samples[@]}" "$DRY_RUN"

if (( DRY_RUN == 0 )); then
    echo "Workflow completed successfully."
    echo "Results: $RUN_DIR"
    echo "Logs: $RUN_LOGS"
fi
