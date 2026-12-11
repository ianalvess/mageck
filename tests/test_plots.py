import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from app.parser import load_gene_summary
from app.plots import build_volcano_plot

fixture = Path(__file__).parent / "fixtures" / "gene_summary.txt"
df = load_gene_summary(fixture)

fig = build_volcano_plot(df, fdr_threshold=0.05, lfc_threshold=1.0)

assert fig.data, "Figure has no traces"
print(f"OK: figure built with {len(fig.data)} trace(s)")

# GENE_A and GENE_B should be flagged significant; GENE_C should not
sig_points = [pt for trace in fig.data if trace.name == "Significant" for pt in trace.hovertext]
print("Significant genes:", sig_points)
assert "GENE_A" in sig_points
assert "GENE_B" in sig_points
assert "GENE_C" not in sig_points
print("OK: significance flags match expected genes")

assert len(build_volcano_plot(df, fdr_threshold=0.0, lfc_threshold=1.0).layout.shapes) == 2

# BIO-004: the log2 Gini index equals MAGeCK's formula (natural log) divided by n / (n - 1)
import math

import numpy as np
import pandas as pd

from app.plots import compute_gini_index


def mageck_gini(values):
    """MAGeCK's mageckcount_gini (0.5.9.5), applied to ln(count + 1)."""
    xs = sorted(math.log(value + 1.0) for value in values)
    n = len(xs)
    weighted = sum((i + 1.0) * xs[i] for i in range(n))
    total = sum(xs) or 1.0
    return 1.0 - 2.0 * (n - weighted / total) / (n - 1)


counts = np.random.default_rng(7).negative_binomial(2, 0.01, size=500)
for size in (10, 100, 500):
    sample = counts[:size]
    ours = compute_gini_index(pd.Series(sample), log_scale=True)
    assert math.isclose(mageck_gini(sample) * (size - 1) / size, ours, rel_tol=1e-9), size
# Textbook values and the all-zero case are unchanged
assert math.isclose(compute_gini_index(pd.Series([1, 1, 1, 1])), 0.0, abs_tol=1e-12)
assert math.isclose(compute_gini_index(pd.Series([0, 0, 0, 1])), 0.75)
assert math.isnan(compute_gini_index(pd.Series([0, 0, 0]), log_scale=True))
print("OK: the log2 Gini index matches MAGeCK's formula up to the n / (n - 1) factor")

# IMP-002: a gene with FDR exactly 0 is drawn just above the other genes without changing hover or significance
def volcano_points(fdrs, lfcs=None, **kwargs):
    lfcs = np.linspace(-3, 3, len(fdrs)) if lfcs is None else lfcs
    frame = pd.DataFrame(
        {"id": [f"G{i}" for i in range(len(fdrs))], "best_fdr": fdrs, "best_lfc": lfcs, "direction": ["neg"] * len(fdrs)}
    )
    points = {}
    for trace in build_volcano_plot(frame, **kwargs).data:
        for gene, y_value, custom in zip(trace.hovertext, trace.y, trace.customdata):
            points[gene] = {"y": float(y_value), "hover_fdr": float(custom[0]), "significance": trace.name}
    return points


# One FDR of exactly 0: drawn one order of magnitude above the smallest non-zero FDR (1e-6 -> y = 6, so 7)
one_zero = volcano_points([0.0, 1e-6, 1e-4, 0.01, 0.2, 0.9])
assert math.isclose(one_zero["G0"]["y"], 7.0), one_zero["G0"]
for gene, fdr in (("G1", 1e-6), ("G2", 1e-4), ("G3", 0.01), ("G4", 0.2), ("G5", 0.9)):
    assert math.isclose(one_zero[gene]["y"], -math.log10(fdr)), gene
assert max(point["y"] for point in one_zero.values()) == one_zero["G0"]["y"] and one_zero["G0"]["y"] < 10
# The hover keeps the true FDR and significance uses the original FDR values
assert one_zero["G0"]["hover_fdr"] == 0.0
assert [one_zero[f"G{i}"]["hover_fdr"] for i in range(1, 6)] == [1e-6, 1e-4, 0.01, 0.2, 0.9]
assert one_zero["G0"]["significance"] == "Significant"
expected_significant = {
    f"G{i}": ("Significant" if fdr < 0.05 and abs(lfc) > 1.0 else "Not significant")
    for i, (fdr, lfc) in enumerate(zip([0.0, 1e-6, 1e-4, 0.01, 0.2, 0.9], np.linspace(-3, 3, 6)))
}
assert {gene: point["significance"] for gene, point in one_zero.items()} == expected_significant

# No zero FDR: the plotted positions are exactly -log10(FDR), as before
no_zero_fdrs = [1e-6, 1e-4, 0.01, 0.2, 0.9]
no_zero = volcano_points(no_zero_fdrs)
for index, fdr in enumerate(no_zero_fdrs):
    assert math.isclose(no_zero[f"G{index}"]["y"], -math.log10(fdr)), index

# NaN FDR stays NaN and does not affect the floor of a zero FDR
with_nan = volcano_points([np.nan, 0.5, 0.01])
assert math.isnan(with_nan["G0"]["y"]) and math.isclose(with_nan["G1"]["y"], -math.log10(0.5))
nan_and_zero = volcano_points([np.nan, 0.0, 1e-3, 0.5])
assert math.isnan(nan_and_zero["G0"]["y"]) and math.isclose(nan_and_zero["G1"]["y"], 4.0)
assert math.isclose(nan_and_zero["G2"]["y"], 3.0)

# All FDRs exactly 0: the 1e-300 fallback is kept
all_zero = volcano_points([0.0, 0.0, 0.0])
assert all(point["y"] == 300.0 and point["hover_fdr"] == 0.0 for point in all_zero.values())
assert all_zero["G0"]["significance"] == "Significant" and all_zero["G1"]["significance"] == "Not significant"
print("OK: an FDR of exactly 0 is drawn just above the other genes; hover, significance, NaN and other positions are unchanged")