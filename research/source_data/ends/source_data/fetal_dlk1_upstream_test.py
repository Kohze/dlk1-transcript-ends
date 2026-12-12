"""Normalize GTEx DLK1 routes to each upstream reference intron and compare tissues within donors."""
from pathlib import Path
import io
import requests
import pandas as pd
import numpy as np
from scipy.stats import binomtest
root=Path(__file__).resolve().parent
def get(url,params):
    r=requests.get(url,params=params,timeout=90)
    r.raise_for_status()
    return r
tracks=get("https://api.genome.ucsc.edu/getData/track",dict(genome="hg38",track="ncbiRefSeq",chrom="chr14",start=100734428,end=100734731)).json()["ncbiRefSeq"]
ref=next(r for r in tracks if r["name"]=="NM_003836.7")
ends=list(map(int,ref["exonEnds"].strip(",").split(",")))
starts=list(map(int,ref["exonStarts"].strip(",").split(",")))
introns=list(zip([i+1 for i in ends[:-1]],starts[1:]))
edges={f"up{i}":v for i,v in enumerate(introns,1)}
meta=pd.read_table("https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv",usecols=["rail_id","SMTSD","SUBJID"]).set_index("rail_id")
meta=meta[meta.SMTSD.isin(["Pituitary","Adrenal Gland"])].copy()
for name,(a,b) in edges.items():
    raw=get("https://snaptron.cs.jhu.edu/gtexv2/snaptron",dict(regions=f"chr14:{a}-{b}",exact=1))
    js=pd.read_table(io.BytesIO(raw.content))
    row=js[(js.start==a)&(js.end==b)&(js.strand=="+")].iloc[0]
    counts={int(k):int(v) for term in row.samples.strip(",").split(",") for k,v in [term.split(":")]}
    assert sum(counts.values())==row.coverage_sum
    meta[name]=pd.Series(counts).reindex(meta.index).fillna(0).astype(int)
local=pd.read_table(root/"fetal_dlk1_gtex_membrane_donors.tsv.gz").set_index(["SMTSD","SUBJID"])
d=meta.groupby(["SMTSD","SUBJID"])[list(edges)].sum().join(local,validate="one_to_one")
d["mean_up"]=d[list(edges)].mean(axis=1)
d.to_csv(root/"fetal_dlk1_upstream_counts.tsv.gz",sep="\t")
pd.DataFrame([(k,*v) for k,v in edges.items()],columns=["name","start1","end1"]).to_csv(root/"fetal_dlk1_upstream_coordinates.tsv",sep="\t",index=False)
d["two"]=d["219"]+d["225"]
out=[]
for subgroup,sel in [("same42",d.three>=10),("upstream_only",d[list(edges)].min(axis=1)>=20)]:
    for num,den in [("303","three"),("303","mean_up"),*[(n,"mean_up") for n in ["219","225","three"]],("225","two"),*[("303",u) for u in edges]]:
        x=(100*d[num]/d[den].replace(0,np.nan))[sel].unstack("SMTSD").dropna()
        delta=x.Pituitary-x["Adrenal Gland"]
        up=(delta>1e-10).sum();down=(delta< -1e-10).sum()
        # Distribution-free confidence interval for the paired median.
        from scipy.stats import binom
        k=int(binom.ppf(.025,len(x),.5))
        lo,hi=np.sort(delta)[[max(k-1,0),min(len(x)-k,len(x)-1)]]
        out.append([subgroup,num,den,len(x),up,down,len(x)-up-down,x.Pituitary.median(),x["Adrenal Gland"].median(),delta.median(),lo,hi,binomtest(up,up+down).pvalue])
tab=pd.DataFrame(out,columns="group numerator denominator pairs higher lower tied pituitary adrenal difference ci_lo ci_hi sign_p".split())
tab.to_csv(root/"fetal_dlk1_upstream_contrasts.tsv",sep="\t",index=False)
print(tab.round(3).to_string(index=False))
