"""Compare the two adult tissues with most GTEx reads supporting the 303-base junction."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest
root=Path(__file__).resolve().parent
df=pd.read_table(root/"fetal_dlk1_gtex_membrane_donors.tsv.gz")
rows=[]
for threshold in [5,10,20,30]:
    t=df[df.three>=threshold].pivot(index="SUBJID",columns="SMTSD",values="percent303")[["Adrenal Gland","Pituitary"]].dropna()
    change=t.Pituitary-t["Adrenal Gland"]
    up,down=(change>0).sum(),(change<0).sum()
    rows.append(dict(minimum=threshold,donors=len(t),higher=up,lower=down,ties=len(t)-up-down,median_pp=change.median(),sign_p=binomtest(up,up+down).pvalue))
    if threshold==10:paired=t.copy()
pd.DataFrame(rows).to_csv(root/"fetal_dlk1_gtex_membrane_paired.tsv",sep="\t",index=False)
plt.rcParams.update({"pdf.fonttype":42,"svg.fonttype":"none","font.size":9,"axes.spines.top":False,"axes.spines.right":False})
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,3.2),layout="constrained")
for _,pair in paired.iterrows():
    a.plot([0,1],pair.values,marker="o",ms=2,color="#316c73" if pair.iloc[1]>pair.iloc[0] else "#a94c37",alpha=.6,lw=.8)
a.set(xticks=[0,1],xticklabels=["Adrenal gland","Pituitary"],xlim=(-.2,1.2),ylabel="303-base share of three junctions (%)")
a.set_title("a   Matched human donors",loc="left",weight="bold")
delta=(paired.Pituitary-paired["Adrenal Gland"]).sort_values()
b.axhline(0,color="grey",lw=.8)
b.scatter(range(1,1+len(delta)),delta,c=np.where(delta>0,"#316c73","#a94c37"),s=13)
b.axhline(delta.median(),color="#333333",ls="--",lw=1)
b.set(xlabel="Donor ordered by difference",ylabel="Pituitary minus adrenal (percentage points)")
b.set_title("b   Within-donor differences",loc="left",weight="bold")
for ext in ["pdf","svg"]:fig.savefig(root/("fetal_dlk1_membrane_paired_figure."+ext))
