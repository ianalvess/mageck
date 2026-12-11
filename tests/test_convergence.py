import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from app.convergence import find_convergent_sgrnas, summarize_gene_convergence

counts = pd.DataFrame(
    {
        "sgRNA": [f"s{i}" for i in range(1, 13)],
        "Gene": ["G1", "G1", "G2", "G2", "G3", "G3", "G4", "G4", "G5", "G5", "G6", "G6"],
        "control1": [100, 100, 100, 100, 50, 100, 100, 100, 100, 100, 100, 100],
        "control2": [100, 100, 100, 100, 50, 100, 100, 100, 100, 100, 100, 100],
        "tumor1": [5000, 4000, 8000, 90, 2000, 100, 100, 100, 150, 130, 100, 100],
        "tumor2": [6000, 3000, 20, 100, 2500, 120, 100, 100, 130, 150, 100, 100],
    }
)
controls = ["control1", "control2"]
replicates = ["tumor1", "tumor2"]

# s3 expands only in tumor1 (a one-replicate jackpot) and must NOT qualify
result = find_convergent_sgrnas(counts, controls, replicates, normalize_depth=False)
print(result[["sgRNA", "Gene", "fold_tumor1", "fold_tumor2"]])
assert result["sgRNA"].tolist() == ["s1", "s2", "s5"]
print("OK: only sgRNAs enriched in every replicate qualify")

summary = summarize_gene_convergence(result, counts)
assert summary["n_sgrnas"] == 3
assert summary["observed_pairs"] == 1  # s1 and s2 both belong to G1
assert abs(summary["expected_pairs"] - 3 / 11) < 1e-9
assert summary["genes"]["Gene"].tolist() == ["G1"]
assert summary["genes"]["n_convergent"].tolist() == [2]
assert summary["genes"]["n_in_library"].tolist() == [2]
print("OK: gene-level convergence summarized against the chance expectation")

empty_column = counts.assign(tumor2=0)
try:
    find_convergent_sgrnas(empty_column, controls, replicates)
    raise AssertionError("Expected ValueError for a column with no reads")
except ValueError:
    print("OK: a column with no reads raises ValueError")

uneven_library = pd.DataFrame({"sgRNA": ["a", "b", "c", "d"], "Gene": ["G1", "G1", "G1", "G2"]})
uneven_summary = summarize_gene_convergence(uneven_library.iloc[[0, 3]], uneven_library)
# P(two random sgRNAs share a gene) = (3 * 2) / (4 * 3) = 0.5; the mean-based formula would give 1/3
assert abs(uneven_summary["expected_pairs"] - 0.5) < 1e-9
print("OK: expected pairs use the real distribution of sgRNAs per gene")

# BIO-001: control sgRNAs (a shared "gene" label such as Non-Targeting) are excluded on request
import numpy as np

from app.convergence import parse_gene_names, split_control_genes, unmatched_control_names

assert parse_gene_names("Non-Targeting, CTRL ,,") == ["Non-Targeting", "CTRL"]
assert parse_gene_names("") == [] and parse_gene_names("  ,  ") == []

labelled = pd.DataFrame(
    {
        "sgRNA": ["a", "b", "c", "d", "e", "f"],
        "Gene": ["Non-Targeting", " nontargeting ", "CTRL", "NTRK1", "NT", None],
    }
)
targeting, controls = split_control_genes(labelled, ["non-targeting", "NonTargeting", " ctrl "])
assert controls["sgRNA"].tolist() == ["a", "b", "c"], controls  # case and surrounding spaces are ignored
assert targeting["sgRNA"].tolist() == ["d", "e", "f"], targeting  # NTRK1, NT and a missing name are kept
assert targeting.index.tolist() == [0, 1, 2] and controls.index.tolist() == [0, 1, 2]
only_nt, _ = split_control_genes(labelled, ["NT"])
assert only_nt["sgRNA"].tolist() == ["a", "b", "c", "d", "f"]  # "NT" matches only the gene named NT, not NTRK1
unchanged, none_found = split_control_genes(labelled, [])
assert unchanged is labelled and none_found.empty  # no names: the very same table comes back
assert split_control_genes(labelled, ["  "])[0] is labelled
assert unmatched_control_names(labelled, ["Non-Targeting", "CTRL", "Scramble", " ntrk1 "]) == ["Scramble"]
print("OK: control genes are matched exactly, case-insensitively and never by prefix")


def screen_with_controls(control_label):
    """100 genes x 4 sgRNAs plus 100 control sgRNAs; GENE1 has two truly enriched sgRNAs, 3 controls expand by noise."""
    rows = [(f"g{g}_{j}", f"GENE{g}", 100, 100, 100, 100) for g in range(1, 101) for j in range(4)]
    rows += [(f"nt_{j}", control_label, 100, 100, 100, 100) for j in range(100)]
    table = pd.DataFrame(rows, columns=["sgRNA", "Gene", "c1", "c2", "t1", "t2"])
    table.loc[table["sgRNA"].isin(["g1_0", "g1_1"]), ["t1", "t2"]] = [5000, 5000]
    table.loc[table["sgRNA"].isin(["nt_0", "nt_1", "nt_2"]), ["t1", "t2"]] = [3000, 3000]
    return table


for label in ("Non-Targeting", "NonTargeting", "CTRL"):
    screen = screen_with_controls(label)
    found = find_convergent_sgrnas(screen, ["c1", "c2"], ["t1", "t2"])

    # Regression guard: without control names the original numbers are unchanged
    plain = summarize_gene_convergence(found, screen)
    assert plain["n_sgrnas"] == 5 and plain["observed_pairs"] == 4, plain
    assert abs(plain["expected_pairs"] - 0.4449) < 1e-3, plain["expected_pairs"]
    assert set(plain["genes"]["Gene"]) == {label, "GENE1"}

    # With the control label: controls leave both the convergent set and the chance baseline
    convergent, convergent_controls = split_control_genes(found, [label.lower()])
    library, library_controls = split_control_genes(screen, [label.lower()])
    assert len(library_controls) == 100 and len(convergent_controls) == 3
    summary = summarize_gene_convergence(convergent, library)
    assert summary["n_sgrnas"] == 2 and summary["observed_pairs"] == 1, summary
    assert abs(summary["expected_pairs"] - 1200 / (400 * 399)) < 1e-9, summary["expected_pairs"]  # 1200 / (400 * 399)
    assert summary["genes"]["Gene"].tolist() == ["GENE1"]
print("OK: excluding control genes removes them from the convergent genes and the chance expectation")

# Depth normalization keeps using every sgRNA, controls included: the folds equal those of the unfiltered run
screen = screen_with_controls("Non-Targeting")
found = find_convergent_sgrnas(screen, ["c1", "c2"], ["t1", "t2"])
convergent, _ = split_control_genes(found, ["Non-Targeting"])
fold_columns = ["fold_t1", "fold_t2"]
assert np.allclose(convergent[fold_columns].to_numpy(), found[found["Gene"] == "GENE1"][fold_columns].to_numpy())
# ... whereas removing the controls before normalizing would change the scaling (so it must not be done)
without_controls_first = find_convergent_sgrnas(screen[screen["Gene"] != "Non-Targeting"], ["c1", "c2"], ["t1", "t2"])
assert not np.allclose(convergent[fold_columns].to_numpy(), without_controls_first[fold_columns].to_numpy())
print("OK: depth normalization still uses all sgRNAs when control genes are excluded")