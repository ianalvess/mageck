import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from app.parser import load_gene_summary

fixture = Path(__file__).parent / "fixtures" / "gene_summary.txt"
df = load_gene_summary(fixture)

print(df[["id", "direction", "best_fdr", "best_lfc"]])

assert df.loc[df["id"] == "GENE_A", "direction"].iloc[0] == "neg"
assert df.loc[df["id"] == "GENE_B", "direction"].iloc[0] == "pos"
print("\nOK: direction escolhida corretamente para GENE_A (neg) e GENE_B (pos)")

import tempfile

import numpy as np
import pandas as pd

from app.consensus import build_consensus_table
from app.plots import build_volcano_plot

GENE_SUMMARY_COLUMNS = [
    "id", "num", "neg|score", "neg|p-value", "neg|fdr", "neg|rank", "neg|goodsgrna", "neg|lfc",
    "pos|score", "pos|p-value", "pos|fdr", "pos|rank", "pos|goodsgrna", "pos|lfc",
]


def load_synthetic(rows):
    """Write (gene, neg_fdr, neg_lfc, pos_fdr, pos_lfc) rows as a gene_summary file with NA for NaN."""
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
synthetic = load_synthetic([
    ("NEG_VALID_POS_NAN", 0.001, -3.0, nan, nan),
    ("NEG_VALID_POS_NAN_LFC", 0.001, -3.0, nan, 0.2),
    ("POS_VALID_NEG_NAN", nan, nan, 0.002, 3.0),
    ("BOTH_NAN", nan, nan, nan, nan),
    ("NORMAL_NEG", 0.001, -3.0, 0.9, -3.0),
    ("NORMAL_POS", 0.9, 3.0, 0.001, 3.0),
    ("TIE", 0.01, -1.0, 0.01, 1.0),
])
by_id = synthetic.set_index("id")

# neg valid, pos missing: must be neg with the neg FDR/LFC, whatever pos|lfc holds
for gene in ("NEG_VALID_POS_NAN", "NEG_VALID_POS_NAN_LFC"):
    assert by_id.loc[gene, "direction"] == "neg", gene
    assert by_id.loc[gene, "best_fdr"] == 0.001 and by_id.loc[gene, "best_lfc"] == -3.0, gene
# pos valid, neg missing: unchanged (pos)
assert by_id.loc["POS_VALID_NEG_NAN", "direction"] == "pos"
assert by_id.loc["POS_VALID_NEG_NAN", "best_fdr"] == 0.002 and by_id.loc["POS_VALID_NEG_NAN", "best_lfc"] == 3.0
# no FDR at all: no direction (not an arbitrary "pos") and no FDR
assert pd.isna(by_id.loc["BOTH_NAN", "direction"]) and pd.isna(by_id.loc["BOTH_NAN", "best_fdr"])
# both valid: unchanged, including the tie-break (equal FDRs -> neg)
assert by_id.loc["NORMAL_NEG", "direction"] == "neg" and by_id.loc["NORMAL_POS", "direction"] == "pos"
assert by_id.loc["TIE", "direction"] == "neg" and by_id.loc["TIE", "best_fdr"] == 0.01 and by_id.loc["TIE", "best_lfc"] == -1.0
print("OK: a missing FDR in one direction no longer hides the other; no FDR means no direction")

# the repository fixture is unaffected (all FDRs valid)
fixture_rows = df.set_index("id")
assert fixture_rows.loc["GENE_A", ["direction", "best_fdr", "best_lfc"]].tolist() == ["neg", 0.002, -3.5]
assert fixture_rows.loc["GENE_B", ["direction", "best_fdr", "best_lfc"]].tolist() == ["pos", 0.001, 4.1]
assert fixture_rows.loc["GENE_C", ["direction", "best_fdr", "best_lfc"]].tolist() == ["pos", 0.7, 0.15]
print("OK: fixture results are unchanged when every FDR is valid")

# downstream: the volcano and the consensus now see the gene that used to drop out
volcano = build_volcano_plot(synthetic)
significant = next(trace for trace in volcano.data if trace.name == "Significant")
significant_y = dict(zip(significant.hovertext, significant.y))
assert "NEG_VALID_POS_NAN" in significant_y and np.isfinite(significant_y["NEG_VALID_POS_NAN"]), significant_y
assert "BOTH_NAN" not in significant_y

consensus = build_consensus_table(rra_df=synthetic).set_index("Gene")
assert bool(consensus.loc["NEG_VALID_POS_NAN", "rra_support"]) is True
assert consensus.loc["NEG_VALID_POS_NAN", "rra_direction"] == "depleted"
assert bool(consensus.loc["BOTH_NAN", "rra_support"]) is False
assert pd.isna(consensus.loc["BOTH_NAN", "rra_direction"])
print("OK: volcano and consensus keep a hit whose other-direction FDR is missing")

# BIO-003: best_fdr is the smaller of the two separate FDRs and the direction follows the FDR, not the LFC sign
bio003 = load_synthetic([
    ("NEG_WINS", 0.002, -3.0, 0.9, -3.0),
    ("POS_WINS", 0.8, 0.2, 0.003, 4.0),
    ("NEG_FDR_POSITIVE_LFC", 0.001, 2.0, 0.5, 2.0),
    ("POS_FDR_NEGATIVE_LFC", 0.5, -2.0, 0.001, -2.0),
    ("TIE_LFC_DIFFER", 0.02, -1.5, 0.02, 2.5),
    ("NON_SIGNIFICANT", 0.8, 0.1, 0.7, 0.15),
]).set_index("id")
# best_fdr is exactly the smaller source FDR, with no adjustment
for gene, expected_fdr in (("NEG_WINS", 0.002), ("POS_WINS", 0.003), ("NON_SIGNIFICANT", 0.7), ("TIE_LFC_DIFFER", 0.02)):
    assert bio003.loc[gene, "best_fdr"] == expected_fdr, gene
assert (bio003["best_fdr"] == bio003[["neg|fdr", "pos|fdr"]].min(axis=1)).all()
# best_lfc comes from the chosen side, whichever sign it has
assert bio003.loc["POS_WINS", "direction"] == "pos" and bio003.loc["POS_WINS", "best_lfc"] == 4.0
# the direction comes from the FDR, not from the sign of the LFC
assert bio003.loc["NEG_FDR_POSITIVE_LFC", "direction"] == "neg" and bio003.loc["NEG_FDR_POSITIVE_LFC", "best_lfc"] == 2.0
assert bio003.loc["POS_FDR_NEGATIVE_LFC", "direction"] == "pos" and bio003.loc["POS_FDR_NEGATIVE_LFC", "best_lfc"] == -2.0
# exact ties choose neg and take the neg LFC even when the pos LFC differs
assert bio003.loc["TIE_LFC_DIFFER", "direction"] == "neg" and bio003.loc["TIE_LFC_DIFFER", "best_lfc"] == -1.5
# a non-significant gene still gets a direction (the smaller FDR)
assert bio003.loc["NON_SIGNIFICANT", "direction"] == "pos" and bio003.loc["NON_SIGNIFICANT", "best_fdr"] == 0.7
print("OK: best_fdr is the smaller separate FDR; direction follows the FDR, not the LFC sign")