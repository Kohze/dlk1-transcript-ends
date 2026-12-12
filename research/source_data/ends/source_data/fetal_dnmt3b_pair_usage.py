"""Compare the two Dlk1 acceptor pairs in each embryo of the Dnmt3b allelic series."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
embryos = pd.read_table(root / "fetal_dnmt3b_donor_specimens.tsv").set_index("sample_acc")
filename = "dlk1_perturbation_junctions.tsv.gz"
edges = pd.read_table(next(p for p in (root/filename, root.parent/filename) if p.exists()))
edges = edges.query("study == 'SRP201807'")
assert embryos.index.is_unique and set(edges.sample_acc) == set(embryos.index)
pairs = embryos[["genotype"]].copy()
for donor, start in [("D", 109459833), ("C", 109459893)]:
    counts = edges[edges.intron_start1 == start].pivot_table(
        index="sample_acc", columns="intron_end1", values="reads", aggfunc="sum", fill_value=0)
    pairs[donor+"_near"] = counts[[109460042,109460045]].sum(axis=1)
    pairs[donor+"_far"] = counts[[109460111,109460117]].sum(axis=1)
    assert pairs[donor+"_far"].equals(embryos[donor] + embryos[donor+"2"])
    pairs[donor+"_far_pct"] = 100*pairs[donor+"_far"]/(pairs[donor+"_far"]+pairs[donor+"_near"])
pairs["gap_pp"] = pairs.D_far_pct - pairs.C_far_pct
pairs.to_csv(root/"fetal_dnmt3b_pair_usage.tsv",sep="\t")
print(pairs.round(2).to_string())
print(pairs.groupby("genotype").gap_pp.mean())
for genotype in ("3bKO","3bKI"):
    subset = pairs[pairs.genotype.isin(["WT",genotype])]
    values = subset.gap_pp.to_numpy()
    delta = subset.loc[subset.genotype==genotype,"gap_pp"].mean()-subset.loc[subset.genotype=="WT","gap_pp"].mean()
    null = []
    for group in combinations(range(len(values)),3):
        mask = np.isin(np.arange(len(values)),group)
        null.append(values[mask].mean()-values[~mask].mean())
    print(genotype,delta,np.mean(np.abs(null)>=abs(delta)-1e-10))
