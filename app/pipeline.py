"""
Wrappers to run MAGeCK subcommands as subprocesses.

These functions shell out to the `mageck` binary (installed via
Bioconda in the Docker image) and return structured results instead
of raising raw subprocess exceptions, so the Streamlit UI can display
clear error messages.
"""

import string
import subprocess
from dataclasses import dataclass
from pathlib import Path


@dataclass
class PipelineResult:
    """Outcome of running a MAGeCK subprocess command.

    Attributes:
        success: True if the command exited with code 0.
        stdout: captured standard output.
        stderr: captured standard error (often contains progress logs too).
        output_prefix: the -n prefix used, useful to locate result files.
    """

    success: bool
    stdout: str
    stderr: str
    output_prefix: str


def _run(command: list[str], output_prefix: str) -> PipelineResult:
    """Run a MAGeCK command and return its outcome.

    A binary that is missing or cannot be executed (OSError) becomes a failed
    PipelineResult with an explanatory message, so the UI can show it. Any other
    exception is a programming error and is not caught.
    """
    try:
        result = subprocess.run(command, capture_output=True, text=True)
    except OSError as error:
        return PipelineResult(
            success=False,
            stdout="",
            stderr=(
                f"Could not run '{command[0]}': {error}. "
                "Is MAGeCK installed and on PATH? (It is included in the Docker image.)"
            ),
            output_prefix=output_prefix,
        )

    return PipelineResult(
        success=result.returncode == 0,
        stdout=result.stdout,
        stderr=result.stderr,
        output_prefix=output_prefix,
    )

# Column names that already exist in a count table; a sample label must not reuse them.
RESERVED_COUNT_COLUMNS = ("sgRNA", "Gene")


def validate_count_inputs(library: str, fastqs: list[str], labels: list[str]) -> list[str]:
    """Check a Run Count selection and return one message per problem found.

    Args:
        library: the sgRNA library file chosen by the user.
        fastqs: the FASTQ file chosen for each sample, in sample order.
        labels: the label typed for each sample, in the same order.

    Returns:
        A list of human-readable problems; an empty list means the selection is valid.
        Nothing is modified or stripped: labels are checked exactly as typed.
    """
    problems = []

    for number, label in enumerate(labels, start=1):
        if label.strip() == "":
            problems.append(f"Label #{number} is empty.")
            continue
        if label != label.strip():
            problems.append(f"Label #{number} ('{label}') has leading or trailing spaces.")
        if "," in label:
            problems.append(f"Label #{number} ('{label}') contains a comma.")
        if label in RESERVED_COUNT_COLUMNS:
            problems.append(f"Label #{number} ('{label}') is a reserved count-table column name; choose another label.")

    numbers_by_label = {}
    for number, label in enumerate(labels, start=1):
        if label.strip() != "":
            numbers_by_label.setdefault(label.casefold(), []).append((number, label))
    for entries in numbers_by_label.values():
        if len(entries) > 1:
            described = ", ".join(f"#{number} ('{label}')" for number, label in entries)
            problems.append(f"Sample labels must be unique, ignoring upper/lower case: samples {described}.")

    numbers_by_file = {}
    for number, fastq in enumerate(fastqs, start=1):
        numbers_by_file.setdefault(fastq, []).append(number)
    for fastq, numbers in numbers_by_file.items():
        if len(numbers) > 1:
            samples = ", ".join(f"#{number}" for number in numbers)
            problems.append(f"FASTQ file '{fastq}' is selected for more than one sample ({samples}).")
        if fastq == library:
            problems.append(
                f"The sgRNA library file '{library}' is also selected as the FASTQ for sample #{numbers[0]}."
            )

    return problems

MAX_RUN_PREFIX_LENGTH = 64
_RUN_PREFIX_CHARACTERS = set(string.ascii_letters + string.digits + "._-")
_RUN_PREFIX_FIRST_CHARACTERS = set(string.ascii_letters + string.digits)


def validate_run_prefix(prefix: str) -> list[str]:
    """Check an output prefix typed by the user and return one message per problem found.

    A valid prefix starts with an ASCII letter or digit, contains only ASCII letters,
    digits, '.', '_' and '-', and is at most 64 characters long. That rules out path
    separators, absolute paths and '..', so the prefix can only name a folder directly
    inside the runs folder. The prefix is checked exactly as typed, never stripped.

    Returns:
        A list of human-readable problems; an empty list means the prefix is valid.
    """
    if prefix.strip() == "":
        return ["Output prefix is empty."]

    problems = []

    if prefix != prefix.strip():
        problems.append(f"Output prefix ('{prefix}') has leading or trailing spaces.")

    not_allowed = sorted({char for char in prefix.strip() if char not in _RUN_PREFIX_CHARACTERS})
    if not_allowed:
        shown = ", ".join(repr(char) for char in not_allowed)
        problems.append(
            f"Output prefix ('{prefix}') contains characters that are not allowed: {shown}. "
            "Use only letters, digits, '.', '_' and '-'."
        )

    if prefix.strip() in (".", ".."):
        problems.append(f"Output prefix cannot be '{prefix.strip()}'.")
    elif prefix.strip()[0] not in _RUN_PREFIX_FIRST_CHARACTERS:
        problems.append(f"Output prefix ('{prefix}') must start with a letter or digit.")

    if len(prefix) > MAX_RUN_PREFIX_LENGTH:
        problems.append(
            f"Output prefix is {len(prefix)} characters long; the maximum is {MAX_RUN_PREFIX_LENGTH}."
        )

    return problems


def run_folder_has_files(runs_root: str | Path, prefix: str) -> bool:
    """Return True if the run folder for this prefix already exists and is not empty.

    The prefix must already have passed validate_run_prefix.
    """
    run_folder = Path(runs_root) / prefix
    return run_folder.is_dir() and any(run_folder.iterdir())

def run_mageck_count(
    fastq_paths: list[str | Path],
    sample_labels: list[str],
    library_path: str | Path,
    output_dir: str | Path,
    output_prefix: str = "mageck_run",
) -> PipelineResult:
    """Run `mageck count` on a set of FASTQ files.

    Args:
        fastq_paths: paths to the FASTQ files, in the same order as sample_labels.
        sample_labels: short names for each sample (e.g. ["control", "treatment"]).
        library_path: path to the sgRNA library CSV file.
        output_dir: directory where output files will be written.
        output_prefix: prefix used for all output file names.

    Returns:
        A PipelineResult with success status and captured logs.
    """
    if len(fastq_paths) != len(sample_labels):
        raise ValueError("fastq_paths and sample_labels must have the same length")

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    command = [
        "mageck",
        "count",
        "-l",
        str(library_path),
        "-n",
        str(output_dir / output_prefix),
        "--sample-label",
        ",".join(sample_labels),
        "--fastq",
        *[str(p) for p in fastq_paths],
    ]

    return _run(command, output_prefix)


def run_mageck_test(
    count_table_path: str | Path,
    treatment_labels: list[str],
    control_labels: list[str],
    output_dir: str | Path,
    output_prefix: str = "mageck_run",
) -> PipelineResult:
    """Run `mageck test` on a count table produced by `mageck count`.

    Args:
        count_table_path: path to the count.txt file (from run_mageck_count).
        treatment_labels: sample labels to treat as the treatment group.
        control_labels: sample labels to treat as the control group.
        output_dir: directory where output files will be written.
        output_prefix: prefix used for all output file names.

    Returns:
        A PipelineResult with success status and captured logs.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    command = [
        "mageck",
        "test",
        "-k",
        str(count_table_path),
        "-t",
        ",".join(treatment_labels),
        "-c",
        ",".join(control_labels),
        "-n",
        str(output_dir / output_prefix),
    ]

    return _run(command, output_prefix)


def run_mageck_mle(
    count_table_path: str | Path,
    design_matrix_path: str | Path,
    output_dir: str | Path,
    output_prefix: str = "mageck_run",
) -> PipelineResult:
    """Run `mageck mle` on a count table with a design matrix.

    Args:
        count_table_path: path to the count.txt file (from run_mageck_count).
        design_matrix_path: path to a MAGeCK-formatted design matrix file.
        output_dir: directory where output files will be written.
        output_prefix: prefix used for all output file names.

    Returns:
        A PipelineResult with success status and captured logs.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    command = [
        "mageck",
        "mle",
        "-k",
        str(count_table_path),
        "-d",
        str(design_matrix_path),
        "-n",
        str(output_dir / output_prefix),
    ]

    return _run(command, output_prefix)