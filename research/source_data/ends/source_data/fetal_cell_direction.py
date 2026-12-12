"""Give each informative sorted cell one vote on the donor--acceptor association."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

root = Path(__file__).resolve().parent
counts = pd.read_table(root / "fetal_sorted_liver_counts.tsv")
votes = []
for _, cell in counts[counts.sorting == "P1 gate, DLK+"].iterrows():
    d_far = cell.D + cell.D2
    c_far = cell.C + cell.C2
    d_total = d_far + cell.D_042 + cell.D_045
    c_total = c_far + cell.C_042 + cell.C_045
    total = d_total + c_total
    far = c_far + d_far
    if min(d_total, c_total, far, total - far) == 0:
        continue
    # Compare proportions by integer cross-products to identify ties exactly.
    x = np.arange(max(0, far - c_total), min(d_total, far) + 1)
    prob = hypergeom.pmf(x, total, far, d_total)
    sign = np.sign(x * total - d_total * far)
    observed = int(np.sign(d_far * total - d_total * far))
    positive = prob[sign > 0].sum()
    negative = prob[sign < 0].sum()
    votes.append(dict(cell=cell.geo_accession, stage=cell["embryonic day"],
                      vote=observed, null_positive_given_decisive=positive/(positive+negative)))
votes = pd.DataFrame(votes)
votes.to_csv(root / "fetal_cell_direction_votes.tsv", sep="\t", index=False)

def evaluate(subset):
    decisive = subset[subset.vote != 0]
    null = np.array([1.0])
    for p in decisive.null_positive_given_decisive:
        null = np.convolve(null, [1-p, p])
    assert np.isclose(null.sum(), 1)
    observed = (decisive.vote > 0).sum()
    pvalue = min(1., 2*min(null[observed:].sum(), null[:observed+1].sum()))
    print(len(subset), len(decisive), observed, np.arange(len(null)) @ null, pvalue)

evaluate(votes)
for stage, subset in votes.groupby("stage"):
    print(stage, end=" ")
    evaluate(subset)
