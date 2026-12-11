import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from app.parser import load_gene_summary
from app.plots import compare_gene_summaries, build_screen_comparison_plot

fixture1 = Path(__file__).parent / "fixtures" / "gene_summary.txt"
fixture2 = Path(__file__).parent / "fixtures" / "gene_summary_screen2.txt"

df1 = load_gene_summary(fixture1)
df2 = load_gene_summary(fixture2)

merged = compare_gene_summaries(df1, df2, fdr_threshold=0.05, label1="Screen1", label2="Screen2")
print(merged[["id", "concordance"]])

# GENE_A should be significant in both -> "Both"
assert merged.loc[merged["id"] == "GENE_A", "concordance"].iloc[0] == "Both"
# GENE_B was significant only in screen 1 -> "Screen1 only"
assert merged.loc[merged["id"] == "GENE_B", "concordance"].iloc[0] == "Screen1 only"
# GENE_D was significant only in screen 2 -> "Screen2 only"
assert merged.loc[merged["id"] == "GENE_D", "concordance"].iloc[0] == "Screen2 only"
print("\nOK: concordance categories match expected values")

fig = build_screen_comparison_plot(merged, label1="Screen1", label2="Screen2")
assert fig.data, "Figure has no traces"
print(f"OK: figure built with {len(fig.data)} trace(s)")

import tempfile

import numpy as np
import pandas as pd

GENE_SUMMARY_COLUMNS = [
    "id", "num", "neg|score", "neg|p-value", "neg|fdr", "neg|rank", "neg|goodsgrna", "neg|lfc",
    "pos|score", "pos|p-value", "pos|fdr", "pos|rank", "pos|goodsgrna", "pos|lfc",
]


def load_synthetic(rows):
    """Write (gene, neg_fdr, neg_lfc, pos_fdr, pos_lfc) rows as a gene_summary file and parse it."""
    table = pd.DataFrame(
        [[gene, 4, 0.1, 0.1, neg_fdr, 1, 1, neg_lfc, 0.1, 0.1, pos_fdr, 1, 1, pos_lfc]
         for gene, neg_fdr, neg_lfc, pos_fdr, pos_lfc in rows],
        columns=GENE_SUMMARY_COLUMNS,
    )
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "gene_summary.txt"
        table.to_csv(path, sep="\t", index=False, na_rep="NA")
        return load_gene_summary(path)


nan = np.nan
screen_a = load_synthetic([
    ("SAME_DEPL", 0.001, -3, 0.9, -3),
    ("SAME_ENR", 0.9, 3, 0.001, 3),
    ("OPPOSITE", 0.001, -3, 0.9, -3),
    ("OPP2", 0.9, 3, 0.001, 3),
    ("ONLY_A", 0.001, -3, 0.9, -3),
    ("NAN_POS", nan, nan, nan, nan),
    ("ONE_SIDED_NAN", 0.001, -3, nan, nan),
    ("NEITHER", 0.9, 0, 0.9, 0),
])
screen_b = load_synthetic([
    ("SAME_DEPL", 0.002, -2, 0.9, -2),
    ("SAME_ENR", 0.9, 2, 0.002, 2),
    ("OPPOSITE", 0.9, 2.5, 0.001, 2.5),
    ("OPP2", 0.001, -2, 0.9, -2),
    ("ONLY_B", 0.001, -3, 0.9, -3),
    ("NAN_POS", 0.001, -3, 0.9, -3),
    ("ONE_SIDED_NAN", 0.001, -3, 0.9, -3),
    ("NEITHER", 0.9, 0, 0.9, 0),
])

opposite_merged = compare_gene_summaries(screen_a, screen_b, label1="A", label2="B")
concordance = dict(zip(opposite_merged["id"], opposite_merged["concordance"]))
assert concordance["SAME_DEPL"] == "Both", concordance
assert concordance["SAME_ENR"] == "Both", concordance
assert concordance["OPPOSITE"] == "Opposite direction", concordance
assert concordance["OPP2"] == "Opposite direction", concordance
# Present in one screen only, or no FDR in either direction (parser leaves best_fdr NaN): never "Opposite direction"
assert concordance["ONLY_A"] == "A only", concordance
assert concordance["ONLY_B"] == "B only", concordance
assert concordance["NAN_POS"] == "B only", concordance
assert concordance["ONE_SIDED_NAN"] == "Both", concordance
assert concordance["NEITHER"] == "Neither", concordance
assert {"direction_A", "direction_B"} <= set(opposite_merged.columns)
print("OK: opposite-direction hits are separated from concordant ones")

# A missing or invalid direction on a gene significant in both screens must raise, not be mislabelled
for bad_direction in (np.nan, None, "xyz"):
    broken = screen_b.copy()
    broken["direction"] = broken["direction"].astype(object)
    broken.loc[broken["id"] == "SAME_DEPL", "direction"] = bad_direction
    try:
        compare_gene_summaries(screen_a, broken, label1="A", label2="B")
        raise AssertionError(f"Expected ValueError for direction {bad_direction!r}")
    except ValueError as error:
        assert "SAME_DEPL" in str(error), error

# ... but an invalid direction on a gene that is not significant in both screens is never consulted
broken = screen_b.copy()
broken["direction"] = broken["direction"].astype(object)
broken.loc[broken["id"] == "ONLY_B", "direction"] = np.nan
broken.loc[broken["id"] == "NEITHER", "direction"] = "xyz"
tolerated = compare_gene_summaries(screen_a, broken, label1="A", label2="B")
assert dict(zip(tolerated["id"], tolerated["concordance"]))["ONLY_B"] == "B only"

try:
    compare_gene_summaries(screen_a.drop(columns="direction"), screen_b, label1="A", label2="B")
    raise AssertionError("Expected ValueError for a missing direction column")
except ValueError as error:
    assert "direction" in str(error), error
print("OK: missing or invalid directions raise ValueError only when they matter")

opposite_fig = build_screen_comparison_plot(opposite_merged, label1="A", label2="B")
traces = {trace.name: trace for trace in opposite_fig.data}
assert set(opposite_merged["concordance"]) <= set(traces), (set(opposite_merged["concordance"]), set(traces))
assert traces["Opposite direction"].marker.color == "#d62728"
assert traces["Both"].marker.color == "#2ca02c"
print("OK: figure has a distinctly coloured 'Opposite direction' trace")

# BUG-004: identical labels would make the per-screen columns collide; fail with a clear message instead
try:
    compare_gene_summaries(screen_a, screen_b, label1="Same", label2="Same")
    raise AssertionError("Expected ValueError for identical labels")
except ValueError as error:
    assert "label1 and label2 must be different" in str(error), error
print("OK: identical screen labels raise a clear ValueError")