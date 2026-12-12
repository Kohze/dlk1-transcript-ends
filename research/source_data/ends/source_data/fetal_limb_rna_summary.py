"""Classify uniquely supported Dlk1 splice junctions and compare libraries as units."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
meta=pd.read_table(root/"fetal_limb_rna_sources.tsv").drop_duplicates("run").set_index("run")
hits=pd.read_table(root/"fetal_limb_rna_hits.tsv.gz",dtype={"acceptor":str})
hits["acceptor"]=hits.acceptor.str.zfill(3)
assert set(hits.acceptor)<={"042","045","111","117"} and set(hits.run)<=set(meta.index)
rows=[]
for mate in (0,1,2):
    for k in (12,15):
        subset=hits[(hits.overhang==k)&((hits.mate==mate)|(mate==0))]
        subset=subset.drop_duplicates(["run","read","donor","acceptor"])
        # A conflicting fragment is excluded in its entirety for this measurement.
        subset=subset[~subset.duplicated(["run","read"],keep=False)]
        for run,info in meta.iterrows():
            counts=subset[subset.run==run].groupby(["donor","acceptor"]).size()
            row=dict(run=run,gsm=info.gsm,genotype=info.genotype,rep=info.rep,mate=mate,overhang=k)
            for donor in ["D","C"]:
                for acc in ["042","045","111","117"]:
                    row[donor+acc]=counts.get((donor,acc),0)
                near=row[donor+"042"]+row[donor+"045"]
                far=row[donor+"111"]+row[donor+"117"]
                total=near+far
                row[donor+"_total"]=total
                row[donor+"_far_pct"]=100*far/total if total else np.nan
                row[donor+"_117_within_far_pct"]=100*row[donor+"117"]/far if far else np.nan
            row["gap_pp"]=row["D_far_pct"]-row["C_far_pct"]
            row["D_share"]=100*row["D_total"]/(row["D_total"]+row["C_total"]) if row["D_total"]+row["C_total"] else np.nan
            rows.append(row)
data=pd.DataFrame(rows)
data.to_csv(root/"fetal_limb_rna_junction_counts.tsv",sep="\t",index=False)
out=[]
for (mate,k),g in data.groupby(["mate","overhang"]):
    for field in ["C_far_pct","D_far_pct","gap_pp","D_share","C_117_within_far_pct","D_117_within_far_pct"]:
        v=g[field].to_numpy()
        if not np.isfinite(v).all():continue
        ko=g.genotype.eq("deltaDNMT3B")
        observed=v[ko].mean()-v[~ko].mean()
        null=[]
        for chosen in combinations(range(len(v)),sum(ko)):
            mask=np.isin(np.arange(len(v)),chosen)
            null.append(v[mask].mean()-v[~mask].mean())
        out.append(dict(mate=mate,overhang=k,measure=field,wt=v[~ko].mean(),ko=v[ko].mean(),
                        ko_minus_wt=observed,p_abs=np.mean(np.abs(null)>=abs(observed)-1e-10)))
summary=pd.DataFrame(out)
summary.to_csv(root/"fetal_limb_rna_genotype_contrasts.tsv",sep="\t",index=False)
print(data.query("mate==0 and overhang==15").round(2).to_string(index=False))
if len(summary):
    print(summary.query("mate==0 and overhang==15").round(3).to_string(index=False))
from fetal_limb_rna_control_sensitivity import comparisons
sources=pd.read_table(root/"fetal_limb_rna_coverage.tsv")
comparisons(data,sources).to_csv(root/"fetal_limb_rna_control_sensitivity.tsv",sep="\t",index=False)
