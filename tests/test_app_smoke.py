"""Smoke test for the Streamlit app: every section must render without raising.

Part 1 renders every section with no data loaded. Part 2 injects the small test
fixtures through st.session_state so the "use last run" code paths (plots, metrics,
download buttons) are executed as well. Run it from the project root.
"""

import logging
import sys
from pathlib import Path

import pandas as pd
from streamlit.testing.v1 import AppTest

ROOT = Path(__file__).resolve().parent.parent
APP_PATH = str(ROOT / "app" / "main.py")
FIXTURES = ROOT / "tests"

# `streamlit run app/main.py` puts the app folder on sys.path, which is why main.py
# uses flat imports (from parser import ...). AppTest does not, so mirror it here.
sys.path.insert(0, str(ROOT / "app"))

# Outside `streamlit run` this logger warns on every run; it is harmless noise.
logging.getLogger("streamlit.runtime.scriptrunner_utils.script_run_context").setLevel(logging.ERROR)


def assert_no_exception(at: AppTest, label: str) -> None:
    assert not at.exception, f"{label} raised: {[getattr(e, 'value', e) for e in at.exception]}"
    print(f"OK: {label}")


def open_section(section: str, session_state: dict | None = None) -> AppTest:
    at = AppTest.from_file(APP_PATH, default_timeout=120)
    for key, value in (session_state or {}).items():
        at.session_state[key] = value
    at.run()
    assert not at.exception, (
        f"Initial render raised: {[getattr(e, 'value', e) for e in at.exception]}"
    )
    at.sidebar.radio[0].set_value(section).run()
    return at


def use_last_run(at: AppTest, radio_key: str) -> None:
    """Switch a data-source radio to its second option (the "use last ..." choice)."""
    radio = at.radio(key=radio_key)
    radio.set_value(radio.options[1]).run()


# Part 1: every section renders with no data loaded
for section_name in ["Pipeline", "Quality Control", "Results", "Comparisons"]:
    assert_no_exception(open_section(section_name), f"section '{section_name}' renders with no data")

# Part 2: "use last run" paths with the small fixtures
count_table = FIXTURES / "fixtures" / "replicate_counts.txt"

at = open_section(
    "Quality Control",
    {"pipeline_countsummary": FIXTURES / "fixtures" / "countsummary.txt", "pipeline_count_table": count_table},
)
use_last_run(at, "mapping_source")
assert_no_exception(at, "Mapping QC with a countsummary")
use_last_run(at, "qc_source")
assert_no_exception(at, "QC Report with a count table")

at = open_section(
    "Results",
    {
        "pipeline_gene_summary": FIXTURES / "fixtures" / "gene_summary.txt",
        "pipeline_mle_gene_summary": FIXTURES / "fixtures" / "mle_gene_summary.txt",
    },
)
use_last_run(at, "volcano_source")
assert_no_exception(at, "Test Results with a gene_summary")
use_last_run(at, "mle_view_source")
assert_no_exception(at, "MLE Results with an MLE gene_summary")
use_last_run(at, "consensus_rra_source")
use_last_run(at, "consensus_mle_source")
assert_no_exception(at, "Consensus with RRA and MLE results")


at = open_section("Comparisons", {"pipeline_count_table": count_table})
use_last_run(at, "replicates_source")
assert_no_exception(at, "Replicate Correlation with a count table")
use_last_run(at, "convergence_source")
at.multiselect(key="convergence_controls").set_value(["control_rep1", "control_rep2"]).run()
at.multiselect(key="convergence_replicates").set_value(["treatment_rep1", "treatment_rep2"]).run()
assert_no_exception(at, "Replicate Convergence with a count table")

# Part 3 (BUG-004): a bad input file or a zero-read column shows an error message, not a traceback
import tempfile


def assert_error_shown(at: AppTest, label: str, expected_text: str) -> list[str]:
    assert not at.exception, f"{label} raised: {[getattr(e, 'value', e) for e in at.exception]}"
    messages = [error.value for error in at.error]
    assert any(expected_text in message for message in messages), (
        f"{label}: no error containing {expected_text!r} in {messages}"
    )
    print(f"OK: {label}")
    return messages


not_a_summary = FIXTURES / "fixtures" / "replicate_counts.txt"  # a count table, not a gene_summary

at = open_section("Results", {"pipeline_gene_summary": not_a_summary})
use_last_run(at, "volcano_source")
assert_error_shown(at, "Test Results reports a file that is not a gene_summary", "Could not read the last test run's gene_summary")

at = open_section("Results", {"pipeline_mle_gene_summary": not_a_summary})
use_last_run(at, "mle_view_source")
assert_error_shown(at, "MLE Results reports a file that is not an MLE gene_summary", "Could not read the last MLE run's gene_summary")

at = open_section("Results", {"pipeline_gene_summary": not_a_summary, "pipeline_mle_gene_summary": not_a_summary})
use_last_run(at, "consensus_rra_source")
assert_error_shown(at, "Consensus reports a bad RRA file", "Could not read the last test run's gene_summary")
use_last_run(at, "consensus_mle_source")
assert_error_shown(at, "Consensus reports a bad MLE file", "Could not read the last MLE run's gene_summary")

with tempfile.TemporaryDirectory() as tmp:
    zero_read_table = Path(tmp) / "zero_read.count.txt"
    zero_read_table.write_text("sgRNA\tGene\tctrl\trep1\trep2\nS1\tG1\t10\t200\t0\nS2\tG1\t8\t5\t0\nS3\tG2\t5\t150\t0\n")
    at = open_section("Comparisons", {"pipeline_count_table": zero_read_table})
    use_last_run(at, "convergence_source")
    at.multiselect(key="convergence_controls").set_value(["ctrl"]).run()
    at.multiselect(key="convergence_replicates").set_value(["rep1", "rep2"]).run()
    messages = assert_error_shown(at, "Convergence names the column without reads", "no reads")
    zero_read_message = next(message for message in messages if "no reads" in message)
    assert "rep2" in zero_read_message and "rep1" not in zero_read_message, zero_read_message

# Part 4 (BUG-005): Run Count is blocked, with a message, while the selection is invalid
import os


def run_count_state(at: AppTest) -> tuple[list[str], bool]:
    """Return the error messages shown and whether the Run mageck count button is disabled."""
    assert not at.exception, f"Run Count raised: {[getattr(e, 'value', e) for e in at.exception]}"
    button = next(b for b in at.button if b.label == "Run mageck count")
    return [error.value for error in at.error], button.disabled


original_cwd = os.getcwd()
with tempfile.TemporaryDirectory() as tmp:
    input_dir = Path(tmp) / "data" / "input"
    input_dir.mkdir(parents=True)
    for name in ("a.fastq", "b.fastq", "lib.csv"):
        (input_dir / name).write_text("")
    os.chdir(tmp)  # data/input is resolved relative to the working directory
    try:
        at = AppTest.from_file(APP_PATH, default_timeout=120)
        at.run()

        # Fresh page: library and both FASTQ selectors sit on the same first file
        messages, disabled = run_count_state(at)
        assert disabled, "Run must be disabled on the default (same-file) selection"
        assert any("more than one sample" in m and "a.fastq" in m for m in messages), messages
        assert any("library" in m and "a.fastq" in m for m in messages), messages
        print("OK: Run Count is blocked on the default selection, with messages")

        at.selectbox(key="library_choice").select("lib.csv").run()
        at.selectbox(key="fastq_choice_1").select("b.fastq").run()
        messages, disabled = run_count_state(at)
        assert not messages and not disabled, (messages, disabled)
        print("OK: Run Count is enabled for a valid selection")

        at.text_input(key="label_0").set_value("Control").run()
        at.text_input(key="label_1").set_value("control").run()
        messages, disabled = run_count_state(at)
        assert disabled and any("unique" in m and "Control" in m for m in messages), (messages, disabled)
        print("OK: Run Count is blocked for case-insensitive duplicate labels")

        at.text_input(key="label_1").set_value(" ctrl2").run()
        messages, disabled = run_count_state(at)
        assert disabled and any("Label #2" in m and "leading or trailing" in m for m in messages), (messages, disabled)

        at.text_input(key="label_1").set_value("Treatment").run()
        messages, disabled = run_count_state(at)
        assert not messages and not disabled, (messages, disabled)
        print("OK: Run Count is enabled again once the labels are fixed")
    finally:
        os.chdir(original_cwd)

# Part 5 (BUG-006): output prefixes are validated and an existing run folder needs explicit confirmation
original_cwd = os.getcwd()
with tempfile.TemporaryDirectory() as tmp:
    input_dir = Path(tmp) / "data" / "input"
    input_dir.mkdir(parents=True)
    for name in ("a.fastq", "b.fastq", "lib.csv", "design.txt"):
        (input_dir / name).write_text("")
    runs_dir = Path(tmp) / "data" / "pipeline_runs"
    for existing in ("mageck_run", "mageck_test", "mle_run", "second_run"):
        (runs_dir / existing).mkdir(parents=True)
        (runs_dir / existing / "old_output.txt").write_text("old")
    (runs_dir / "empty_run").mkdir()  # an existing but empty folder is not a conflict
    count_table = Path(tmp) / "counts.txt"
    count_table.write_text("sgRNA\tGene\tctrl1\tctrl2\ttrt1\ttrt2\nS1\tG1\t10\t12\t20\t22\nS2\tG1\t5\t6\t9\t8\n")

    def pipeline_button(at: AppTest, label: str):
        return next(b for b in at.button if b.label == label)

    def prefix_state(at: AppTest, button_label: str, prefix: str):
        """Return (errors, overwrite warnings for this prefix's folder, Run button disabled).

        All three tabs render on one page, so only warnings about this prefix's own folder count.
        """
        assert not at.exception, f"Pipeline raised: {[getattr(e, 'value', e) for e in at.exception]}"
        return (
            [error.value for error in at.error],
            [w.value for w in at.warning if f"data/pipeline_runs/{prefix} already contains files" in w.value],
            pipeline_button(at, button_label).disabled,
        )

    os.chdir(tmp)  # data/input and data/pipeline_runs are resolved relative to the working directory
    try:
        at = AppTest.from_file(APP_PATH, default_timeout=120)
        at.session_state["pipeline_count_table"] = count_table
        at.run()
        # A valid Run Count selection, and a valid Run Test group assignment
        at.selectbox(key="library_choice").select("lib.csv").run()
        at.selectbox(key="fastq_choice_1").select("b.fastq").run()
        at.multiselect(key=f"test_control_labels::{count_table}").set_value(["ctrl1", "ctrl2"]).run()
        at.multiselect(key=f"test_treatment_labels::{count_table}").set_value(["trt1", "trt2"]).run()

        tabs = [
            ("count", "count_output_prefix", "Run mageck count", "mageck_run", "count_overwrite"),
            ("test", "test_output_prefix", "Run mageck test", "mageck_test", "test_overwrite"),
            ("mle", "mle_output_prefix", "Run MAGeCK MLE", "mle_run", "mle_overwrite"),
        ]
        for name, prefix_key, button_label, default_prefix, overwrite_key in tabs:
            # Existing non-empty default folder: warning shown and Run disabled until confirmed
            errors, warnings, disabled = prefix_state(at, button_label, default_prefix)
            assert disabled and warnings, (name, warnings, disabled)
            checkbox = at.checkbox(key=f"{overwrite_key}::{default_prefix}")
            assert checkbox.value is False
            checkbox.check().run()
            errors, warnings, disabled = prefix_state(at, button_label, default_prefix)
            assert not disabled, (name, errors, disabled)

            # Ticking never carries over to a different existing folder
            at.text_input(key=prefix_key).set_value("second_run").run()
            errors, warnings, disabled = prefix_state(at, button_label, "second_run")
            assert disabled and warnings, (name, warnings, disabled)
            assert at.checkbox(key=f"{overwrite_key}::second_run").value is False

            # A new folder and an existing but empty folder need no confirmation
            for fresh in (f"{name}_fresh", "empty_run"):
                at.text_input(key=prefix_key).set_value(fresh).run()
                errors, warnings, disabled = prefix_state(at, button_label, fresh)
                assert not warnings and not disabled, (name, fresh, errors, warnings, disabled)

            # Unsafe prefixes are rejected with a message and no overwrite checkbox
            for unsafe in ("../escape", "/tmp/abs", "a/b", " padded", ""):
                at.text_input(key=prefix_key).set_value(unsafe).run()
                errors, warnings, disabled = prefix_state(at, button_label, unsafe)
                assert disabled and any("Output prefix" in e for e in errors), (name, unsafe, errors, disabled)
                assert not warnings, (name, unsafe, warnings)

            # Coming back to the first folder asks again: the earlier tick does not persist
            at.text_input(key=prefix_key).set_value(default_prefix).run()
            errors, warnings, disabled = prefix_state(at, button_label, default_prefix)
            assert disabled and warnings, (name, warnings, disabled)
            assert at.checkbox(key=f"{overwrite_key}::{default_prefix}").value is False
        print("OK: all three Pipeline tabs validate prefixes and require confirmation to overwrite")
    finally:
        os.chdir(original_cwd)

# Part 6 (BIO-001): control gene names are optional, matched exactly, and change the convergence results
with tempfile.TemporaryDirectory() as tmp:
    rows = ["sgRNA\tGene\tc1\tc2\tt1\tt2"]
    for gene_number in range(1, 101):
        for guide in range(4):
            enriched = gene_number == 1 and guide < 2
            rows.append(f"g{gene_number}_{guide}\tGENE{gene_number}\t100\t100\t{5000 if enriched else 100}\t{5000 if enriched else 100}")
    for guide in range(100):
        expanded = guide < 3
        rows.append(f"nt_{guide}\tNon-Targeting\t100\t100\t{3000 if expanded else 100}\t{3000 if expanded else 100}")
    screen_counts = Path(tmp) / "screen_counts.txt"
    screen_counts.write_text("\n".join(rows) + "\n")

    def convergence_state(at: AppTest):
        assert not at.exception, f"Convergence raised: {[getattr(e, 'value', e) for e in at.exception]}"
        metrics = {metric.label: metric.value for metric in at.metric}
        captions = [caption.value for caption in at.caption]
        warnings = [warning.value for warning in at.warning if "control gene names" in warning.value]
        return metrics, captions, warnings

    at = open_section("Comparisons", {"pipeline_count_table": screen_counts})
    use_last_run(at, "convergence_source")
    at.multiselect(key="convergence_controls").set_value(["c1", "c2"]).run()
    at.multiselect(key="convergence_replicates").set_value(["t1", "t2"]).run()

    # Empty field (default): the control label is treated like any gene, exactly as before
    assert at.text_input(key="convergence_control_genes").value == ""
    metrics, captions, warnings = convergence_state(at)
    assert metrics["Convergent sgRNAs"] == "5" and metrics["Same-gene pairs observed"] == "4", metrics
    assert metrics["Expected by chance"] == "0.4449", metrics
    assert not warnings and not any("control sgRNAs" in caption for caption in captions), (warnings, captions)
    assert at.session_state["convergence_result"]["Gene"].tolist().count("Non-Targeting") == 3
    print("OK: Convergence is unchanged when no control names are entered")

    # Control name typed in another case with surrounding spaces: controls are excluded and the noise rate is shown
    at.text_input(key="convergence_control_genes").set_value("  non-targeting ").run()
    metrics, captions, warnings = convergence_state(at)
    assert metrics["Convergent sgRNAs"] == "2" and metrics["Same-gene pairs observed"] == "1", metrics
    assert metrics["Expected by chance"] == "0.0075", metrics
    assert any("3 of 100 control sgRNAs also pass the thresholds (3.0%)" in caption for caption in captions), captions
    assert not warnings, warnings
    assert "Non-Targeting" not in at.session_state["convergence_result"]["Gene"].tolist()
    print("OK: Convergence excludes control sgRNAs and reports how many of them pass the thresholds")

    # A mistyped name is reported and nothing is excluded for it; a correct name next to it still works
    at.text_input(key="convergence_control_genes").set_value("NonTargeting").run()
    metrics, captions, warnings = convergence_state(at)
    assert warnings and "NonTargeting" in warnings[0], warnings
    assert metrics["Same-gene pairs observed"] == "4", metrics
    assert not any("control sgRNAs" in caption for caption in captions), captions
    at.text_input(key="convergence_control_genes").set_value("Non-Targeting, CTRL").run()
    metrics, captions, warnings = convergence_state(at)
    assert warnings and "CTRL" in warnings[0] and "Non-Targeting" not in warnings[0], warnings
    assert metrics["Same-gene pairs observed"] == "1", metrics
    print("OK: unmatched control names are reported without blocking the matched ones")

print("OK: all sections render without exceptions")

# Part 7 (BIO-002): the consensus rejects duplicate gene IDs, warns about poor overlap and shows provenance
with tempfile.TemporaryDirectory() as tmp:
    rra_text = (FIXTURES / "fixtures" / "gene_summary.txt").read_text()
    mle_text = (FIXTURES / "fixtures" / "mle_gene_summary.txt").read_text()
    rra_lines = rra_text.splitlines()
    duplicated_rra = Path(tmp) / "duplicated_rra.txt"
    duplicated_rra.write_text("\n".join(rra_lines + [rra_lines[1]]) + "\n")
    other_library_mle = Path(tmp) / "other_library_mle.txt"
    other_library_mle.write_text(mle_text.replace("GENE_", "OTHER_"))
    good_rra = FIXTURES / "fixtures" / "gene_summary.txt"
    good_mle = FIXTURES / "fixtures" / "mle_gene_summary.txt"

    def consensus_state(at: AppTest):
        assert not at.exception, f"Consensus raised: {[getattr(e, 'value', e) for e in at.exception]}"
        errors = [error.value for error in at.error if "Duplicate gene IDs" in error.value]
        warnings = [warning.value for warning in at.warning if "smaller set" in warning.value]
        built = any(metric.label == "Genes supported by at least 1 method" for metric in at.metric)
        return errors, warnings, built

    at = open_section("Results", {"pipeline_gene_summary": good_rra, "pipeline_mle_gene_summary": good_mle})
    use_last_run(at, "consensus_rra_source")
    use_last_run(at, "consensus_mle_source")
    errors, warnings, built = consensus_state(at)
    assert built and not errors and not warnings, (errors, warnings, built)
    print("OK: Consensus with matching gene IDs shows no duplicate error or overlap warning")

    at = open_section("Results", {"pipeline_gene_summary": duplicated_rra, "pipeline_mle_gene_summary": good_mle})
    use_last_run(at, "consensus_rra_source")
    use_last_run(at, "consensus_mle_source")
    errors, warnings, built = consensus_state(at)
    assert len(errors) == 1 and "RRA" in errors[0] and "GENE_A" in errors[0] and not built, (errors, built)
    print("OK: Consensus blocks the table when the RRA input has duplicate gene IDs")

    at = open_section("Results", {"pipeline_gene_summary": good_rra, "pipeline_mle_gene_summary": other_library_mle})
    use_last_run(at, "consensus_rra_source")
    use_last_run(at, "consensus_mle_source")
    errors, warnings, built = consensus_state(at)
    assert built and not errors and len(warnings) == 1 and "RRA and MLE" in warnings[0], (errors, warnings, built)
    print("OK: Consensus warns, without blocking, when RRA and MLE gene names do not overlap")

    # Convergence provenance is recorded by the convergence run and shown in the consensus
    count_path = Path(tmp) / "conv_counts.txt"
    count_path.write_text(
        "sgRNA\tGene\tctrl\trep1\trep2\n"
        + "".join(f"S{i}\tG{i // 2}\t100\t100\t100\n" for i in range(200))
        + "E1\tGENE_A\t100\t5000\t5000\nE2\tGENE_A\t100\t5000\t5000\n"
    )
    at = open_section("Comparisons", {"pipeline_count_table": count_path})
    use_last_run(at, "convergence_source")
    at.multiselect(key="convergence_controls").set_value(["ctrl"]).run()
    at.multiselect(key="convergence_replicates").set_value(["rep1", "rep2"]).run()
    assert not at.exception, [getattr(e, "value", e) for e in at.exception]
    run = at.session_state["convergence_run"]
    assert run["counts"] == str(count_path) and run["controls"] == ["ctrl"] and run["replicates"] == ["rep1", "rep2"], run
    assert run["min_reads"] == 100 and run["min_fold"] == 10.0 and run["control_genes"] == [] and run["n_sgrnas"] == 2, run
    assert at.session_state["convergence_result"]["Gene"].tolist() == ["GENE_A", "GENE_A"]

    at.sidebar.radio[0].set_value("Results").run()
    at.session_state["pipeline_gene_summary"] = good_rra
    use_last_run(at, "consensus_conv_source")
    assert not at.exception, [getattr(e, "value", e) for e in at.exception]
    captions = [caption.value for caption in at.caption]
    assert any(c.startswith("Convergence run: counts") and "conv_counts.txt" in c and "2 convergent sgRNAs" in c for c in captions), captions
    print("OK: Consensus shows where the last convergence result came from")

    at.radio(key="consensus_conv_source").set_value("Upload CSV").run()
    captions = [caption.value for caption in at.caption]
    assert "No provenance recorded for an uploaded CSV." in captions, captions
    assert not any(c.startswith("Convergence run:") for c in captions), captions
    print("OK: Consensus says that an uploaded convergence CSV has no recorded provenance")

    # Convergent genes from another library are reported against the RRA and MLE gene sets
    at = open_section(
        "Results",
        {
            "pipeline_gene_summary": good_rra,
            "pipeline_mle_gene_summary": good_mle,
            "convergence_result": pd.DataFrame({"Gene": ["X1", "X1", "X2"]}),
        },
    )
    use_last_run(at, "consensus_rra_source")
    use_last_run(at, "consensus_mle_source")
    use_last_run(at, "consensus_conv_source")
    errors, warnings, built = consensus_state(at)
    assert built and len(warnings) == 2 and all("convergence" in w for w in warnings), (warnings, built)
    print("OK: Consensus warns when the convergent genes do not match the RRA and MLE genes")

    # Part 8 (BIO-003): the RRA FDR and direction convention is explained next to the results
    at = open_section("Results", {"pipeline_gene_summary": FIXTURES / "fixtures" / "gene_summary.txt"})
    use_last_run(at, "volcano_source")
    assert not at.exception, [getattr(e, "value", e) for e in at.exception]
    captions = [caption.value for caption in at.caption]
    assert any(
        "smaller of its two one-sided FDRs" in c and "not a corrected two-sided FDR" in c and "not by the sign" in c for
        c in captions), captions
    print("OK: Test Results explains the better-of-two-one-sided-FDRs convention")

    at = open_section(
        "Results",
        {
            "pipeline_gene_summary": FIXTURES / "fixtures" / "gene_summary.txt",
            "pipeline_mle_gene_summary": FIXTURES / "fixtures" / "mle_gene_summary.txt",
        },
    )
    use_last_run(at, "consensus_rra_source")
    use_last_run(at, "consensus_mle_source")
    assert not at.exception, [getattr(e, "value", e) for e in at.exception]
    captions = [caption.value for caption in at.caption]
    assert any(
        "The RRA FDR is the smaller of the neg and pos one-sided FDRs" in c and "not the sign of rra_lfc" in c for c in
        captions), captions
    assert any("'mixed' means the supporting methods disagree on direction." in c for c in captions), captions
    print("OK: Consensus explains the RRA FDR and direction convention")

    # Part 9 (BIO-004): the zero-count text is accurate
    original_cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp:
        input_dir = Path(tmp) / "data" / "input"
        input_dir.mkdir(parents=True)
        unobserved_counts = Path(tmp) / "unobserved.count.txt"
        unobserved_counts.write_text(
            "sgRNA\tGene\tc1\tc2\ns1\tG1\t10\t12\ns2\tG1\t0\t0\ns3\tG2\t0\t0\ns4\tG2\t7\t9\n"
        )
        os.chdir(tmp)  # data/input is resolved relative to the working directory
        try:
            at = open_section("Pipeline", {"pipeline_count_table": unobserved_counts})
            warnings = [w.value for w in at.warning if "zero reads in every sample" in w.value and "median" in w.value]
            assert warnings and all(
                "leaves them out of the median calculation" in w and "30%" in w and "45%" in w and "total-count" in w
                and "distort" not in w
                for w in warnings
            ), warnings
            print(
                "OK: the never-observed sgRNA warning explains the zero-count fraction instead of 'distort median normalization'")
        finally:
            os.chdir(original_cwd)

# Part 11 (IMP-002): Test Results explains FDR-zero genes only when the file has them
with tempfile.TemporaryDirectory() as tmp:
    lines = (FIXTURES / "fixtures" / "gene_summary.txt").read_text().splitlines()
    header = lines[0].split("\t")
    zero_fdr_path = Path(tmp) / "zero_fdr_gene_summary.txt"
    edited_rows = []
    for line in lines[1:3]:
        fields = line.split("\t")
        fields[header.index("neg|fdr")] = "0"
        fields[header.index("pos|fdr")] = "0" if fields[0] == "GENE_B" else fields[header.index("pos|fdr")]
        edited_rows.append("\t".join(fields))
    zero_fdr_path.write_text("\n".join([lines[0]] + edited_rows + lines[3:]) + "\n")

    def volcano_captions(gene_summary_path):
        at = open_section("Results", {"pipeline_gene_summary": gene_summary_path})
        use_last_run(at, "volcano_source")
        assert not at.exception, [getattr(e, "value", e) for e in at.exception]
        return [caption.value for caption in at.caption if "FDR of exactly 0" in caption.value]

    captions = volcano_captions(FIXTURES / "fixtures" / "gene_summary.txt")
    assert not captions, captions
    print("OK: Test Results shows no zero-FDR caption when no gene has an FDR of exactly 0")

    captions = volcano_captions(zero_fdr_path)
    assert len(captions) == 1, captions
    assert captions[0].startswith("2 genes have an FDR of exactly 0."), captions
    assert "display convention" in captions[0] and "true FDR" in captions[0], captions
    print("OK: Test Results counts the genes with an FDR of exactly 0 and explains their plotted position")