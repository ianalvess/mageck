import sys
from pathlib import Path
from unittest.mock import patch, MagicMock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from app.pipeline import run_mageck_count, run_mageck_test, run_mageck_mle
import tempfile

TMP_DIR = tempfile.mkdtemp()

# Fake a successful subprocess result, without actually running mageck
fake_result = MagicMock()
fake_result.returncode = 0
fake_result.stdout = "done"
fake_result.stderr = ""

with patch("app.pipeline.subprocess.run", return_value=fake_result) as mock_run:
    result = run_mageck_count(
        fastq_paths=["control.fastq", "treatment.fastq"],
        sample_labels=["control", "treatment"],
        library_path="library.csv",
        output_dir=TMP_DIR,
        output_prefix="test_run",
    )

    assert result.success is True
    assert result.output_prefix == "test_run"

    called_command = mock_run.call_args[0][0]
    print("Command built:", " ".join(called_command))

    assert called_command[0] == "mageck"
    assert called_command[1] == "count"
    assert "--sample-label" in called_command
    assert "control,treatment" in called_command
    assert "control.fastq" in called_command
    assert "treatment.fastq" in called_command

print("\nOK: command constructed correctly and result parsed correctly")

# Test the mismatched-length validation
try:
    run_mageck_count(
        fastq_paths=["only_one.fastq"],
        sample_labels=["control", "treatment"],
        library_path="library.csv",
        output_dir=TMP_DIR,
    )
    raise AssertionError("Expected ValueError for mismatched lengths")
except ValueError:
    print("OK: mismatched fastq_paths/sample_labels correctly raises ValueError")

# Test run_mageck_test with a mocked subprocess call
with patch("app.pipeline.subprocess.run", return_value=fake_result) as mock_run:
    result = run_mageck_test(
        count_table_path="tests/tmp_output/test_run.count.txt",
        treatment_labels=["treatment"],
        control_labels=["control"],
        output_dir=TMP_DIR,
        output_prefix="test_run_analysis",
    )

    assert result.success is True

    called_command = mock_run.call_args[0][0]
    print("\nCommand built:", " ".join(called_command))

    assert called_command[0] == "mageck"
    assert called_command[1] == "test"
    assert "-t" in called_command
    assert "treatment" in called_command
    assert "-c" in called_command
    assert "control" in called_command

print("OK: mageck test command constructed correctly")

# Test run_mageck_mle with a mocked subprocess call
with patch("app.pipeline.subprocess.run", return_value=fake_result) as mock_run:
    result = run_mageck_mle(
        count_table_path="tests/tmp_output/test_run.count.txt",
        design_matrix_path="tests/tmp_output/design.txt",
        output_dir=TMP_DIR,
        output_prefix="test_run_mle",
    )

    assert result.success is True

    called_command = mock_run.call_args[0][0]
    print("\nCommand built:", " ".join(called_command))

    assert called_command[0] == "mageck"
    assert called_command[1] == "mle"
    assert "-d" in called_command
    assert "design.txt" in called_command[called_command.index("-d") + 1]

print("OK: mageck mle command constructed correctly")

# BUG-004: a missing or non-executable mageck binary must come back as a failed result, not a traceback
wrappers = {
    "count": lambda: run_mageck_count(
        fastq_paths=["a.fastq"], sample_labels=["a"], library_path="library.csv",
        output_dir=TMP_DIR, output_prefix="missing_binary",
    ),
    "test": lambda: run_mageck_test(
        count_table_path="counts.txt", treatment_labels=["t"], control_labels=["c"],
        output_dir=TMP_DIR, output_prefix="missing_binary",
    ),
    "mle": lambda: run_mageck_mle(
        count_table_path="counts.txt", design_matrix_path="design.txt",
        output_dir=TMP_DIR, output_prefix="missing_binary",
    ),
}
for name, call in wrappers.items():
    for error in (FileNotFoundError(2, "No such file or directory"), PermissionError(13, "Permission denied")):
        with patch("app.pipeline.subprocess.run", side_effect=error):
            result = call()
        assert result.success is False, (name, error)
        assert result.stdout == "", (name, error)
        assert "mageck" in result.stderr and "installed" in result.stderr, (name, result.stderr)
        assert result.output_prefix == "missing_binary", (name, result.output_prefix)
print("OK: a missing or non-executable mageck returns a failed PipelineResult for count, test and mle")

# Only execution errors are handled: an unexpected exception is a bug and must still propagate
with patch("app.pipeline.subprocess.run", side_effect=RuntimeError("unexpected")):
    try:
        wrappers["test"]()
        raise AssertionError("Expected RuntimeError to propagate")
    except RuntimeError:
        pass
print("OK: unexpected exceptions are not swallowed")

# BUG-005: validate_count_inputs flags bad Run Count selections and accepts valid ones
from app.pipeline import validate_count_inputs

assert validate_count_inputs("lib.csv", ["a.fastq", "b.fastq"], ["Control", "Treatment"]) == []


def problems_for(library, fastqs, labels):
    return validate_count_inputs(library, fastqs, labels)


found = problems_for("lib.csv", ["a.fastq", "a.fastq", "b.fastq"], ["s1", "s2", "s3"])
assert len(found) == 1 and "'a.fastq'" in found[0] and "#1, #2" in found[0], found

found = problems_for("lib.csv", ["a.fastq", "b.fastq"], ["Control", "control"])
assert len(found) == 1 and "'Control'" in found[0] and "'control'" in found[0] and "#1" in found[0] and "#2" in found[0], found

found = problems_for("lib.csv", ["a.fastq", "b.fastq"], ["s1", ""])
assert found == ["Label #2 is empty."], found
found = problems_for("lib.csv", ["a.fastq", "b.fastq"], ["s1", "   "])
assert found == ["Label #2 is empty."], found

for padded in (" s2", "s2 "):
    found = problems_for("lib.csv", ["a.fastq", "b.fastq"], ["s1", padded])
    assert len(found) == 1 and "Label #2" in found[0] and "leading or trailing spaces" in found[0], found

found = problems_for("lib.csv", ["a.fastq", "b.fastq"], ["s1", "x,y"])
assert len(found) == 1 and "Label #2" in found[0] and "comma" in found[0], found

for reserved in ("sgRNA", "Gene"):
    found = problems_for("lib.csv", ["a.fastq", "b.fastq"], ["s1", reserved])
    assert len(found) == 1 and f"'{reserved}'" in found[0] and "reserved" in found[0], found

found = problems_for("a.fastq", ["a.fastq", "b.fastq"], ["s1", "s2"])
assert len(found) == 1 and "library" in found[0] and "'a.fastq'" in found[0] and "sample #1" in found[0], found

# Every problem is reported, none is hidden behind another
found = problems_for("a.fastq", ["a.fastq", "a.fastq", "b.fastq"], ["x", "X", ""])
assert len(found) == 4, found
assert any("empty" in m for m in found) and any("unique" in m for m in found), found
assert any("more than one sample" in m for m in found) and any("library" in m for m in found), found
print("OK: validate_count_inputs accepts valid selections and reports each kind of problem")

# BUG-006: validate_run_prefix and run_folder_has_files protect the run folders
from app.pipeline import validate_run_prefix, run_folder_has_files

for good in ("mageck_run", "run-1", "A.b_c", "x", "9lives", "a" * 64):
    assert validate_run_prefix(good) == [], good

for bad, expected_text in [
    ("", "empty"),
    ("   ", "empty"),
    (" x", "leading or trailing spaces"),
    ("x ", "leading or trailing spaces"),
    ("/tmp/x", "not allowed"),
    ("../../x", "not allowed"),
    ("a/b", "not allowed"),
    ("x\\y", "not allowed"),
    ("my run", "not allowed"),
    ("caf\u00e9", "not allowed"),
    (".", "cannot be"),
    ("..", "cannot be"),
    (".hidden", "must start with a letter or digit"),
    ("-x", "must start with a letter or digit"),
    ("_x", "must start with a letter or digit"),
    ("a" * 65, "maximum is 64"),
]:
    found = validate_run_prefix(bad)
    assert found and any(expected_text in message for message in found), (bad, found)

# Nothing is stripped or rewritten: a padded name is rejected, not accepted in cleaned form
assert validate_run_prefix(" x") != [] and validate_run_prefix("x") == []

with tempfile.TemporaryDirectory() as runs_root:
    assert run_folder_has_files(runs_root, "missing") is False
    (Path(runs_root) / "empty_run").mkdir()
    assert run_folder_has_files(runs_root, "empty_run") is False
    (Path(runs_root) / "used_run").mkdir()
    (Path(runs_root) / "used_run" / "used_run.count.txt").write_text("x")
    assert run_folder_has_files(runs_root, "used_run") is True
print("OK: validate_run_prefix rejects unsafe prefixes and run_folder_has_files detects used folders")