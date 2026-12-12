"""Check whether paired RNA quality or the choice of upstream intron changes the contrasts."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
meta=pd.read_table("https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv",usecols=["SMTSD","SUBJID","SMRIN"])
rin=pd.to_numeric(meta.SMRIN,errors="coerce").groupby([meta.SMTSD,meta.SUBJID]).median().rename("RIN")
df=pd.read_table(root/"fetal_dlk1_upstream_counts.tsv.gz").set_index(["SMTSD","SUBJID"]).join(rin)
df.RIN.to_csv(root/"fetal_dlk1_gtex_sample_rin.tsv",sep="\t")
t=df[df.three>=10].unstack("SMTSD").dropna(subset=[("three","Pituitary"),("three","Adrenal Gland")])
delta_rin=t["RIN"]["Pituitary"]-t["RIN"]["Adrenal Gland"]
rows=[]
for subset,idx in [("all",t.index),("RIN within one",t.index[abs(delta_rin)<=1])]:
    for u in ["up1","up2","up3","up4","mean_up"]:
        for n in ["219","225","303"]:
            scores=100*t[n].loc[idx]/t[u].loc[idx]
            delta=scores["Pituitary"]-scores["Adrenal Gland"]
            rows.append([subset,u,n,len(delta),(delta>0).sum(),(delta<0).sum(),delta.median()])
out=pd.DataFrame(rows,columns="subset denominator route pairs higher lower median".split())
out.to_csv(root/"fetal_dlk1_upstream_quality.tsv",sep="\t",index=False);print(out.query("denominator=='mean_up'"));print(delta_rin.describe())
