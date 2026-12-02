============================================================
INTRODUCTION TO BIOINFORMATICS AND COMPUTATIONAL BIOLOGY
BASH SCRIPTING EVALUATION - FIRST WEEK
============================================================

Author: Tuan Dung Luong
Student number: fc68097
Project: Project_ibbc_Tuan_Dung_Luong

1. PROJECT OBJECTIVE
------------------------------------------------------------

This project implements an automated, reproducible and
portable workflow for paired-end FASTQ quality control
and preprocessing.

The workflow uses FastQC, Trimmomatic and MultiQC.
It supports configurable parameters, interactive execution,
non-interactive batch processing, dry-run validation,
independent analysis runs and execution logging.


2. PROJECT DIRECTORY STRUCTURE
------------------------------------------------------------

Project_ibbc_Tuan_Dung_Luong/
    1_raw_data/
    2_metadata/
    3_reference/
    4_results/
    5_scripts/
    6_logs/
    7_tmp/

1_raw_data: Original sequencing data.
2_metadata: Sample manifests and metadata.
3_reference: Reference files and annotations, when required.
4_results: Quality reports and processed FASTQ files.
5_scripts: Evaluation scripts and documentation.
6_logs: Execution logs, parameters and software versions.
7_tmp: Temporary files, when required.


3. SOFTWARE REQUIREMENTS
------------------------------------------------------------

- Bash
- Conda
- FastQC
- Trimmomatic
- MultiQC
- Java, as required by the installed tools
- Python 3 (standard library)

The workflow detects the required bioinformatics tools
in existing Conda environments.

CONDA_ROOT can be configured if Conda is installed in
a different location.

FASTQC_ENV, TRIM_ENV and MULTIQC_ENV can be specified
to override automatic environment detection.

ADAPTERS can be specified to select an appropriate
Trimmomatic adapter reference file.


4. EVALUATION 1 - DIRECTORY CREATION
------------------------------------------------------------

Script: evaluation1.sh

Purpose:
Automatically create a standardized project directory
structure using a Bash array and a for loop.

Usage:

    bash 5_scripts/evaluation1.sh

Preview without creating directories:

    bash 5_scripts/evaluation1.sh --dry-run

The script uses mkdir -p, allowing repeated execution
without removing or overwriting existing project contents.

The PROJECT environment variable allows the user to
specify an alternative project directory.


5. INPUT DATA AND SAMPLE MANIFEST
------------------------------------------------------------

The workflow uses a tab-separated sample manifest:

    2_metadata/fastq_manifest.tsv

The required columns are:

    sample_id    R1    R2

Each row identifies one paired-end sample and its
corresponding FASTQ files.

Both absolute and project-relative FASTQ paths are
supported. Project-relative paths improve portability.

The workflow validates the manifest structure, sample
identifiers, duplicate IDs and input file availability.

The demonstration dataset contains one paired-end
sample with four read pairs of 80 bases each.


6. EVALUATION 2 - AUTOMATED QC WORKFLOW
------------------------------------------------------------

Script: evaluation2_workflow.sh

The workflow performs the following operations:

1. Validate configuration and input data.
2. Detect required software environments.
3. Create independent result and log directories.
4. Record software versions and analysis settings.
5. Perform FastQC on raw paired-end reads.
6. Perform adapter removal and quality trimming using
   Trimmomatic in paired-end mode.
7. Perform FastQC on retained paired reads.
8. Generate separate MultiQC reports for raw and
   trimmed data.
9. Record commands, execution status and errors.

Original FASTQ files are not modified.

Trimmomatic produces paired and unpaired output files.
Post-trimming FastQC is performed on the paired outputs.


6.1. INTERACTIVE MODE
------------------------------------------------------------

Run:

    bash 5_scripts/evaluation2_workflow.sh

The user can choose:

    1 - Run with default/current parameters
    2 - Run with custom parameters
    3 - Exit without processing

The user may change the following parameters:

    THREADS
    WINDOW
    QUALITY
    MIN_LENGTH

Press Enter to retain the displayed value.

The script displays the selected configuration and
requests confirmation before execution.

A run ID is generated automatically unless another
run ID is supplied.


6.2. DEFAULT PARAMETERS
------------------------------------------------------------

THREADS    = 2
WINDOW     = 4
QUALITY    = 20
MIN_LENGTH = 50

Default Trimmomatic settings:

    SLIDINGWINDOW:4:20
    MINLEN:50

The demonstration uses Phred+33 quality encoding
and the TruSeq3-PE adapter reference.

Adapter selection must be checked for compatibility
with the sequencing library when using other datasets.


6.3. NON-INTERACTIVE BATCH MODE
------------------------------------------------------------

Example:

    RUN_ID=my_batch_run \
    THREADS=2 \
    QUALITY=25 \
    MIN_LENGTH=60 \
    WINDOW=4 \
    bash 5_scripts/evaluation2_workflow.sh --batch

This mode supports automated execution without
interactive user input.

Parameters can be changed without editing source code.


6.4. DRY-RUN MODE
------------------------------------------------------------

    bash 5_scripts/evaluation2_workflow.sh --dry-run

This mode validates inputs and displays the planned
commands without executing the QC analysis or
creating analysis output directories.


6.5. SCALABILITY VALIDATION
------------------------------------------------------------

    MANIFEST="$PWD/2_metadata/fastq_manifest_scale101.tsv" \
    bash 5_scripts/evaluation2_workflow.sh --dry-run

The scalability manifest contains 101 sample IDs.

The workflow successfully validated all 101 entries
and generated the corresponding planned commands.

These entries reuse the demonstration FASTQ pair.
They are not 101 independent biological samples.

The scalability test was performed in dry-run mode,
not as a full computational performance benchmark.


6.6. RERUNNING AND DATA PROTECTION
------------------------------------------------------------

Different parameter combinations can be evaluated
without modifying the script.

Each run uses its own RUN_ID and stores results
and logs in separate directories.

Existing run directories are protected against
accidental overwriting.

This enables comparison of different preprocessing
settings while preserving previous results.


6.7. EXECUTION LOGGING
------------------------------------------------------------

Each completed run records:

    settings.txt
    manifest.tsv
    commands.log
    status.tsv
    Individual stdout and stderr log files

The logs preserve analysis parameters, input sample
information, software environments, software versions,
executed commands and execution status.

If a processing command fails, the workflow reports
the failing step and stops execution.


7. EVALUATION 3 - AUTOMATED QC COMPARISON
------------------------------------------------------------

Script: evaluation3_qc_summary.sh

This script automatically summarizes and compares
completed workflow runs.

It extracts information from:

    - Run settings
    - Execution status files
    - Trimmomatic logs
    - Raw FastQC ZIP reports
    - Trimmed FastQC ZIP reports

The summary includes:

    - Run ID and sample ID
    - Processing parameters
    - Input read pairs
    - Surviving read pairs
    - Forward-only surviving reads
    - Reverse-only surviving reads
    - Dropped read pairs
    - Paired-read retention percentage
    - Raw and trimmed sequence lengths
    - Per-base sequence quality module status
    - Adapter content module status

The script checks read-count consistency between
Trimmomatic and FastQC reports.

Usage:

    bash 5_scripts/evaluation3_qc_summary.sh \
        qc_trial_01 qc_trial_02

The output is a tab-separated table suitable for
downstream analysis in R, Python or spreadsheet software.

To export a comparison table:

    bash 5_scripts/evaluation3_qc_summary.sh \
        qc_trial_01 qc_trial_02 > comparison.tsv


8. VALIDATION RESULTS
------------------------------------------------------------

The following analysis runs were completed:

Run ID                  Quality    Minimum length
qc_trial_01             20         50
qc_trial_02             30         70
qc_menu_default_test    20         50
qc_menu_custom_test     25         60
qc_batch_final_test     25         60

All five runs retained the four input read pairs.

Paired-read retention: 100%.
Dropped read pairs: 0.
Sequence length before and after trimming: 80 bp.

The FastQC per-base sequence quality and adapter
content modules reported PASS for both read directions
before and after trimming.

These tests demonstrate workflow functionality and
parameter configurability.

The small demonstration dataset does not establish
which preprocessing parameters are biologically optimal.


9. REPRODUCIBILITY AND PORTABILITY
------------------------------------------------------------

The workflow supports reproducibility through:

    - Configurable parameters
    - Project-relative FASTQ paths
    - Recorded input manifests
    - Software version logging
    - Command logging
    - Independent run directories
    - Input validation
    - Error handling

To reproduce the workflow on another dataset, prepare
a compatible sample manifest, ensure that the required
software is available, and select suitable preprocessing
parameters.

Exact reproducibility also requires equivalent input
data, software versions and adapter references.


10. LIMITATIONS
------------------------------------------------------------

The demonstration dataset is deliberately small.

The 101-entry dry-run validates workflow construction
and input handling, but does not measure processing
performance on 101 independent sequencing samples.

Samples are processed sequentially. Individual tools
use the configured thread count.

The QC summary supports parameter evaluation but does
not automatically select an optimal parameter combination.

Earlier fastp demonstration results are retained as
historical outputs. The final Evaluation 2 workflow
uses FastQC, Trimmomatic and MultiQC.

============================================================
END OF DOCUMENTATION
============================================================

11. VERIFIED SOFTWARE VERSIONS
------------------------------------------------------------
=== fastqc ===
FastQC v0.13.0
Error while loading conda entry point: conda-anaconda-tos (cannot import name 'CondaPreCommand' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-telemetry (cannot import name 'CondaRequestHeader' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-tos (cannot import name 'CondaPreCommand' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-telemetry (cannot import name 'CondaRequestHeader' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
=== trimmomatic ===
0.41
Error while loading conda entry point: conda-anaconda-tos (cannot import name 'CondaPreCommand' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-telemetry (cannot import name 'CondaRequestHeader' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-tos (cannot import name 'CondaPreCommand' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-telemetry (cannot import name 'CondaRequestHeader' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
=== multiqc ===
multiqc, version 1.35
Error while loading conda entry point: conda-anaconda-tos (cannot import name 'CondaPreCommand' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-telemetry (cannot import name 'CondaRequestHeader' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-tos (cannot import name 'CondaPreCommand' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Error while loading conda entry point: conda-anaconda-telemetry (cannot import name 'CondaRequestHeader' from 'conda.plugins' (/home/fc68097/miniconda3/lib/python3.14/site-packages/conda/plugins/__init__.py))
Python 3.14.7
GNU bash, version 5.3.9(1)-release (x86_64-pc-linux-gnu)
git version 2.53.0
