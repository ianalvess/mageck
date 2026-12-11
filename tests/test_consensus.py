import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from app.consensus import build_consensus_table

rra = pd.DataFrame(
    {
        "id": ["G1", "G2", "G3", "G4"],
        "best_fdr": [0.01, 0.2, 0.01, 0.5],
        "best_lfc": [3.0, 1.0, -2.0, 0.1],
        "direction": ["pos", "pos", "neg", "pos"],
    }
)
mle = pd.DataFrame(
    {
        "Gene": ["G1", "G2", "G3", "G5"],
        "T|beta": [5.0, 4.0, 1.0, -2.0],
        "T|fdr": [0.01, 0.01, 0.02, 0.03],
        "T|wald-fdr": [0.9, 0.9, 0.9, 0.9],
    }
)
convergent = pd.DataFrame({"sgRNA": ["a", "b", "c"], "Gene": ["G1", "G1", "G2"]})

table = build_consensus_table(rra_df=rra, mle_df=mle, convergent_df=convergent, mle_condition="T")
print(table[["Gene", "methods_supporting", "consensus_direction", "n_convergent"]])

assert table["Gene"].tolist() == ["G1", "G3", "G2", "G5", "G4"]
rows = table.set_index("Gene")
assert rows.loc["G1", "methods_supporting"] == 3
assert rows.loc["G1", "consensus_direction"] == "enriched"
assert rows.loc["G3", "consensus_direction"] == "mixed"  # RRA says depleted, MLE says enriched
assert rows.loc["G5", "consensus_direction"] == "depleted"  # only MLE supports it
assert rows.loc["G4", "methods_supporting"] == 0 and rows.loc["G4", "consensus_direction"] == ""
assert rows.loc["G2", "n_convergent"] == 1 and rows.loc["G5", "n_convergent"] == 0
print("OK: consensus counts supporting methods and flags direction conflicts")

wald_table = build_consensus_table(mle_df=mle, mle_condition="T", mle_fdr_suffix="wald-fdr")
assert wald_table["methods_supporting"].sum() == 0
print("OK: the MLE FDR column follows mle_fdr_suffix")

for bad_call in (lambda: build_consensus_table(), lambda: build_consensus_table(mle_df=mle)):
    try:
        bad_call()
        raise AssertionError("Expected ValueError")
    except ValueError:
        pass
print("OK: missing inputs raise ValueError")

unstable = pd.DataFrame({"Gene": ["U1", "U2"], "T|beta": [20.0, 2.0], "T|fdr": [0.001, 0.001]})
capped = build_consensus_table(mle_df=unstable, mle_condition="T").set_index("Gene")
assert bool(capped.loc["U1", "mle_unstable"]) and capped.loc["U1", "methods_supporting"] == 0
assert not bool(capped.loc["U2", "mle_unstable"]) and capped.loc["U2", "methods_supporting"] == 1
uncapped = build_consensus_table(mle_df=unstable, mle_condition="T", mle_max_abs_beta=None).set_index("Gene")
assert uncapped.loc["U1", "methods_supporting"] == 1
print("OK: unstable MLE betas are flagged and do not count as support")

# BIO-002: duplicate gene IDs are rejected, and barely overlapping inputs are reported
from app.consensus import describe_duplicate_genes, find_duplicate_genes, gene_overlap_report

assert find_duplicate_genes(rra, mle) == {}
assert find_duplicate_genes(None, None) == {}
rra_duplicated = pd.concat([rra, rra.iloc[[0]]], ignore_index=True)
mle_duplicated = pd.concat([mle, mle.iloc[[1, 1]]], ignore_index=True)
assert find_duplicate_genes(rra_duplicated, mle) == {"rra": ["G1"]}
assert find_duplicate_genes(rra, mle_duplicated) == {"mle": ["G2"]}
assert find_duplicate_genes(rra_duplicated, mle_duplicated) == {"rra": ["G1"], "mle": ["G2"]}
message = describe_duplicate_genes({"rra": ["G1"], "mle": [f"M{i}" for i in range(8)]})
assert "RRA" in message and "G1" in message and "and 3 more" in message, message
for bad_rra, bad_mle, source in ((rra_duplicated, mle, "RRA"), (rra, mle_duplicated, "MLE")):
    try:
        build_consensus_table(rra_df=bad_rra, mle_df=bad_mle, mle_condition="T")
    except ValueError as error:
        assert "Duplicate gene IDs" in str(error) and source in str(error), error
    else:
        raise AssertionError(f"duplicate {source} gene IDs should raise ValueError")
# The convergence table has one row per sgRNA, so repeated genes there are normal
assert len(build_consensus_table(convergent_df=convergent)) == 2
print("OK: duplicate RRA or MLE gene IDs are detected and rejected")

assert gene_overlap_report(rra, mle) == []  # 3 of 4 shared
assert gene_overlap_report(rra, None, None) == []
assert gene_overlap_report(rra, mle, convergent) == []
exactly_half = pd.DataFrame({"Gene": ["G1", "G2", "X1", "X2"]})
assert gene_overlap_report(rra, exactly_half) == []  # 2 of 4 equals the threshold: no warning
other_library = pd.DataFrame({"Gene": ["X1", "X2", "X3"], "T|beta": 1.0, "T|fdr": 0.01})
report = gene_overlap_report(rra, other_library)
assert len(report) == 1 and "RRA and MLE" in report[0] and "Only 0 of the 3" in report[0], report
# The smaller set sets the denominator: 2 of 2 convergent genes are in a large RRA table
assert gene_overlap_report(rra, None, convergent) == []
wrong_convergent = pd.DataFrame({"Gene": ["X1", "X1", "X2"]})
report = gene_overlap_report(rra, mle, wrong_convergent)
assert len(report) == 2 and "RRA and convergence" in report[0] and "MLE and convergence" in report[1], report
report = gene_overlap_report(rra, pd.DataFrame({"Gene": ["g1 ", "g2", "x"]}))
assert len(report) == 1 and "Ignoring case and surrounding spaces would match 2" in report[0], report
assert "Ignoring case" not in gene_overlap_report(rra, other_library)[0]
# Names are never merged or renamed: build_consensus_table keeps exact matching
loose = build_consensus_table(rra_df=rra, mle_df=pd.DataFrame({"Gene": ["g1"], "T|beta": 1.0, "T|fdr": 0.01}), mle_condition="T")
assert len(loose) == 5, loose
print("OK: low gene-name overlap is reported without changing the merge")

# BIO-003: rra_direction follows the FDR choice, not the sign of best_lfc, and only supported genes get a consensus direction
rra_bio003 = pd.DataFrame(
    {
        "id": ["NEG_POSITIVE_LFC", "POS_NEGATIVE_LFC", "NON_HIT"],
        "best_fdr": [0.001, 0.002, 0.7],
        "best_lfc": [2.0, -2.0, 0.1],
        "direction": ["neg", "pos", "pos"],
    }
)
bio003 = build_consensus_table(rra_df=rra_bio003).set_index("Gene")
assert bio003.loc["NEG_POSITIVE_LFC", "rra_direction"] == "depleted" and bio003.loc["NEG_POSITIVE_LFC", "rra_lfc"] == 2.0
assert bio003.loc["POS_NEGATIVE_LFC", "rra_direction"] == "enriched" and bio003.loc["POS_NEGATIVE_LFC", "rra_lfc"] == -2.0
assert bio003.loc["NEG_POSITIVE_LFC", "consensus_direction"] == "depleted"
assert bio003.loc["POS_NEGATIVE_LFC", "consensus_direction"] == "enriched"
# a non-hit keeps its rra_direction column value but has no support and no consensus direction
assert bool(bio003.loc["NON_HIT", "rra_support"]) is False
assert bio003.loc["NON_HIT", "rra_direction"] == "enriched" and bio003.loc["NON_HIT", "consensus_direction"] == ""
assert bio003.loc["NON_HIT", "rra_fdr"] == 0.7
print("OK: rra_direction follows the FDR choice, not the LFC sign; non-hits get no consensus direction")