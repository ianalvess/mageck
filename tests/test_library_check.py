import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from app.library_check import (
    filter_observed,
    observed_mask,
    summarize_observed,
    write_observed_count_table,
)

counts = pd.DataFrame(
    {
        "sgRNA": ["HGLibA_1", "HGLibA_2", "HGLibA_3", "HGLibB_1", "HGLibB_2"],
        "Gene": ["G1", "G1", "G2", "G1", "G2"],
        "control1": [10, 0, 5, 0, 0],
        "tumor1": [0, 0, 7, 0, 0],
    }
)
samples = ["control1", "tumor1"]

# HGLibA_2 and both HGLibB sgRNAs have no reads in any sample
assert observed_mask(counts, samples).tolist() == [True, False, True, False, False]

summary = summarize_observed(counts, samples)
print(summary["by_prefix"])
assert summary["total"] == 5
assert summary["unobserved"] == 3
assert summary["by_prefix"].loc["HGLibA", "unobserved"] == 1
assert summary["by_prefix"].loc["HGLibB", "observed"] == 0
assert summary["by_prefix"].loc["HGLibB", "unobserved"] == 2

filtered = filter_observed(counts, samples)
assert filtered["sgRNA"].tolist() == ["HGLibA_1", "HGLibA_3"]
print("OK: unobserved sgRNAs are detected, summarized by prefix and filtered")

with tempfile.TemporaryDirectory() as tmp:
    source = Path(tmp) / "counts.txt"
    target = Path(tmp) / "out" / "counts.observed.txt"
    counts.to_csv(source, sep="\t", index=False)

    result = write_observed_count_table(source, target)
    written = pd.read_csv(target, sep="\t")

    assert result == {"kept": 2, "removed": 3}
    assert written["sgRNA"].tolist() == ["HGLibA_1", "HGLibA_3"]
    assert written.columns.tolist() == ["sgRNA", "Gene", "control1", "tumor1"]
print("OK: filtered count table written with the expected sgRNAs and columns")

from app.library_check import count_sample_columns

count_table = pd.DataFrame(
    {"sgRNA": ["a", "b"], "Gene": ["G1", "G2"], "control1": [1, 2], "tumor1": [3, 4]}
)
assert count_sample_columns(count_table) == ["control1", "tumor1"]

gene_summary = pd.DataFrame({"id": ["G1"], "num": [3], "neg|score": [0.1], "neg|fdr": [0.5]})
assert count_sample_columns(gene_summary) == []

sgrna_summary = pd.DataFrame({"sgrna": ["a"], "Gene": ["G1"], "LFC": [1.0], "FDR": [0.1]})
assert count_sample_columns(sgrna_summary) == []

count_summary = pd.DataFrame({"Label": ["c1"], "Reads": [10], "GiniIndex": [0.1], "Zerocounts": [5]})
assert count_sample_columns(count_summary) == []

assert count_sample_columns(count_table.assign(tumor1=[-1, 4])) == ["control1"]
print("OK: only per-sample count columns are accepted")

numeric_ids = pd.DataFrame(
    {
        "sgRNA": [1, 2, 3, 4],
        "Gene": [1017, 1017, 2099, 2099],
        "control1": [10, 0, 0, 0],
        "tumor1": [12, 0, 0, 0],
    }
)
assert count_sample_columns(numeric_ids) == ["control1", "tumor1"]
assert observed_mask(numeric_ids, count_sample_columns(numeric_ids)).tolist() == [True, False, False, False]

numeric_summary = summarize_observed(numeric_ids, ["control1", "tumor1"])  # numeric sgRNA IDs must not crash
assert numeric_summary["total"] == 4 and numeric_summary["unobserved"] == 3

assert count_sample_columns(count_table.iloc[:, :2]) == []  # identifiers only, no samples
print("OK: numeric sgRNA/Gene IDs are not treated as sample columns")

with tempfile.TemporaryDirectory() as tmp:
    source = Path(tmp) / "numeric_ids.count.txt"
    target = Path(tmp) / "out" / "numeric_ids.observed.count.txt"
    source.write_text(
        "sgRNA\tGene\tcontrol1\ttumor1\n"
        "00123\t0017\t10\t12\n"
        "00124\t0017\t0\t0\n"
        "00125\t2099\t0\t0\n"
        "00126\t2099\t0\t4\n"
    )

    result = write_observed_count_table(source, target)
    assert result == {"kept": 2, "removed": 2}, result

    lines = target.read_text().splitlines()
    assert lines[0] == "sgRNA\tGene\tcontrol1\ttumor1"
    assert lines[1:] == ["00123\t0017\t10\t12", "00126\t2099\t0\t4"], lines  # leading zeros preserved
print("OK: never-observed sgRNAs are removed and leading zeros in IDs are preserved")

with tempfile.TemporaryDirectory() as tmp:
    ids_only = Path(tmp) / "ids_only.txt"
    ids_only.write_text("sgRNA\tGene\nsg1\tG1\nsg2\tG2\n")
    try:
        write_observed_count_table(ids_only, Path(tmp) / "out.txt")
        raise AssertionError("Expected ValueError for a table without sample columns")
    except ValueError:
        pass
    assert not (Path(tmp) / "out.txt").exists()

    summary_table = Path(tmp) / "gene_summary.txt"
    summary_table.write_text("id\tnum\tneg|score\tneg|fdr\nG1\t3\t0.1\t0.5\n")
    try:
        write_observed_count_table(summary_table, Path(tmp) / "out2.txt")
        raise AssertionError("Expected ValueError for a summary table")
    except ValueError:
        pass
print("OK: tables without sample columns (or summary tables) raise ValueError and write nothing")