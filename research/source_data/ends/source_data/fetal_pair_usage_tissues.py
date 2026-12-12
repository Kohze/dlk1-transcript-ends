"""Compare four shared Dlk1 acceptors in fetal tissues in two developmental series."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
tables = []
for cohort, sample in [("encode", "biosample"), ("independent", "unit")]:
    name = f"dlk1_{cohort}_junctions.tsv.gz"
    path = next(p for p in (root/name, root.parent/name) if p.is_file())
    raw = pd.read_table(path)
    raw["day"] = pd.to_numeric(raw.age.astype(str).str.removeprefix("E"), errors="coerce")
    raw = raw[raw.day.notna()]
    keys = [sample, "tissue", "day"]
    counts = raw.pivot_table(index=keys, columns=["intron_start1","intron_end1"],
                             values="reads", aggfunc="sum", fill_value=0)
    out = pd.DataFrame(index=counts.index)
    for donor,start in [("C",109459893),("D",109459833)]:
        out[donor+"_near"] = counts[start,109460042] + counts[start,109460045]
        out[donor+"_far"] = counts[start,109460111] + counts[start,109460117]
        out[donor+"_total"] = out[donor+"_near"] + out[donor+"_far"]
        out[donor+"_far_pct"] = 100*out[donor+"_far"]/out[donor+"_total"]
    out["gap_pp"] = out.D_far_pct-out.C_far_pct
    tables.append(out.reset_index().rename(columns={sample:"specimen"}).assign(cohort=cohort))
data = pd.concat(tables, ignore_index=True)
assert not data.duplicated(["cohort","specimen"]).any()
data.to_csv(root/"fetal_pair_usage_tissues.tsv",index=False,sep="\t")
for depth in [10,20,40]:
    eligible = data[data[["D_total","C_total"]].min(axis=1)>=depth]
    print(depth,eligible.groupby(["cohort","tissue"]).gap_pp.agg(["size","median",lambda x:(x>0).sum()]).round(1))

# Exact conditional inference pools information from sparse libraries while retaining
# each specimen's margins. Only the four shared acceptors enter the comparison.
import numpy as np
from scipy.stats import hypergeom, false_discovery_control

def conditional_test(group):
    null = np.array([1.0])
    observed = offset = informative = 0
    above = below = 0
    for row in group.itertuples():
        total = row.D_total + row.C_total
        near = row.D_near + row.C_near
        low = max(0, near-row.C_total)
        high = min(row.D_total, near)
        if low == high:
            continue
        informative += 1
        above += row.gap_pp > 0
        below += row.gap_pp < 0
        observed += row.D_near
        offset += low
        x = np.arange(low, high+1)
        null = np.convolve(null, hypergeom.pmf(x,total,near,row.D_total))
    assert np.isclose(null.sum(),1)
    expected = offset + null @ np.arange(len(null))
    index = observed-offset
    p = min(1.,2*min(null[:index+1].sum(),null[index:].sum()))
    return dict(informative=informative,positive=above,negative=below,
                D_near=observed,expected_D_near=expected,p=p)
rows = []
for (cohort,tissue),group in data.groupby(["cohort","tissue"]):
    rows.append(dict(cohort=cohort,tissue=tissue,**conditional_test(group)))
summary = pd.DataFrame(rows)
summary["adjusted_p"] = false_discovery_control(summary.p)
summary.to_csv(root/"fetal_pair_usage_tissue_tests.tsv",sep="\t",index=False)
print(summary.round(4).to_string(index=False))

heart = data[data.tissue=="heart"]
shared = set.intersection(*(set(g.day) for _,g in heart.groupby("cohort")))
print("Shared cardiac sampling days:", sorted(shared))
for cohort, group in heart[heart.day.isin(shared)].groupby("cohort"):
    print(cohort, conditional_test(group))
