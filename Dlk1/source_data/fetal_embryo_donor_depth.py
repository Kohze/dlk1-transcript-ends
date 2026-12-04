"""Separate read-depth sensitivity from genotype evidence for whole-embryo Dlk1 donor use."""
from itertools import combinations, permutations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import betaln
from scipy.stats import hypergeom
root=Path(__file__).resolve().parent
early=pd.read_table(root/"fetal_auclair_embryo_junctions.tsv").rename(columns={"D_all":"D","C_all":"C"})
early["group"]=early.sample_title.str.extract(r"RNA-Seq (WT|3BKO)",expand=False).replace({"3BKO":"KO"})
fname="dlk1_perturbation_junctions.tsv.gz"
edges=pd.read_table(next(p for p in (root/fname,root.parent/fname) if p.is_file()))
late=edges.query("study=='SRP201807' and intron_start1 in [109459833,109459893]").pivot_table(index="sample_acc",columns="intron_start1",values="reads",aggfunc="sum",fill_value=0)
late=late.rename(columns={109459833:"D",109459893:"C"}).join(pd.read_table(root/"fetal_dnmt3b_donor_specimens.tsv").set_index("sample_acc").genotype)
late["group"]=late.genotype.replace({"3bKO":"KO","3bKI":"KI"})
merged=pd.concat([early.set_index("sample_acc").assign(stage="E8.5"),late.assign(stage="E11.5")])[["stage","group","C","D"]]
merged["total"]=merged.C+merged.D
merged["D_pct"]=100*merged.D/merged.total
merged.to_csv(root/"fetal_embryo_donor_depth_specimens.tsv",sep="\t")
tests=[]
for stage,g in merged.groupby("stage"):
    for test_group in sorted(set(g.group)-{"WT"}):
        sub=g[g.group.isin(["WT",test_group])]
        wt=sub[sub.group=="WT"]
        test=sub[sub.group==test_group]
        assert len(wt)==len(test)==3
        v=sub.D_pct.to_numpy()
        delta=test.D_pct.mean()-wt.D_pct.mean()
        null=[]
        for ids in combinations(range(6),3):
            m=np.isin(range(6),ids)
            null.append(v[m].mean()-v[~m].mean())
        tests.append(dict(stage=stage,comparison=test_group,wt_mean=wt.D_pct.mean(),mutant_mean=test.D_pct.mean(),difference_pp=delta,
                          exact_p=np.mean(np.abs(null)>=abs(delta)-1e-10)))
pd.DataFrame(tests).to_csv(root/"fetal_embryo_donor_depth_tests.tsv",sep="\t",index=False)
wt=merged.query("stage=='E8.5' and group=='WT'")
mut=merged.query("stage=='E8.5' and group=='KO'")
rows=[]
for matches in permutations(wt.itertuples()):
    without_replacement=1.
    predictive=1.
    for ref,obs in zip(matches,mut.itertuples()):
        without_replacement*=hypergeom.pmf(0,ref.total,ref.D,obs.total)
        a,b=ref.D+.5,ref.C+.5
        predictive*=np.exp(betaln(a,b+obs.total)-betaln(a,b))
    rows.append(dict(wt_order=",".join(r.Index for r in matches),mutant_order=",".join(mut.index),
                     p_zero_subsample=without_replacement,p_zero_jeffreys=predictive))
s=pd.DataFrame(rows)
s.to_csv(root/"fetal_embryo_donor_depth_rarefaction.tsv",sep="\t",index=False)
print(pd.DataFrame(tests).round(4));print(s.describe().round(5));print(merged)
