"""Compare conditional and all-acceptor liver-forebrain contrasts on identical prenatal specimens."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
raw=pd.read_table(root/"fetal_prenatal_tissue_donor_reads.tsv")
counts=raw.pivot_table(index=["study","age","tissue","specimen"],columns="acceptor",values="reads",aggfunc="sum")
s=pd.DataFrame({"n":counts.sum(axis=1),"pair_n":counts[109460111]+counts[109460117],"C2":counts[109460117]}).reset_index()
s["within"]=100*s.C2/s.pair_n
s["all_donor"]=100*s.C2/s.n
rows=[]
for minimum in (1,20):
    kept=s[s.pair_n.ge(minimum)]
    for (study,age),g in kept.groupby(["study","age"]):
        liver=g[g.tissue.eq("liver")]
        brain=g[g.tissue.eq("forebrain")]
        if min(len(liver),len(brain))<2:
            continue
        row=dict(study=study,age=age,minimum=minimum,liver_n=len(liver),forebrain_n=len(brain))
        for key,den in [("within","pair_n"),("all_donor","n")]:
            row[key]=liver[key].mean()-brain[key].mean()
            row[key+"_pooled"]=100*(liver.C2.sum()/liver[den].sum()-brain.C2.sum()/brain[den].sum())
        rows.append(row)
out=pd.DataFrame(rows)
previous=pd.read_table(root/"fetal_external_tissue_contrasts.tsv").dropna(subset=["difference"])
compare=out.merge(previous,left_on=["study","age","minimum"],right_on=["study","age","min_reads"],validate="one_to_one")
assert len(out)==len(previous)==len(compare)
np.testing.assert_allclose(compare.within,compare.difference,atol=1e-10)
out.to_csv(root/"fetal_prenatal_tissue_donor_contrasts.tsv",sep="\t",index=False)
print(out.round(1).to_string(index=False))
