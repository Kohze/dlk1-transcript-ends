"""Resolve human DLK1 junctions by adult GTEx tissue and donor in Snaptron gtexv2."""
from pathlib import Path
import io
import requests
import pandas as pd

root=Path(__file__).resolve().parent
meta=pd.read_table("https://snaptron.cs.jhu.edu/data/gtexv2/samples.tsv",usecols=["rail_id","SUBJID","SMTSD","SAMPID"])
assert meta.rail_id.is_unique
meta=meta.set_index("rail_id")
q=requests.get("https://snaptron.cs.jhu.edu/gtexv2/snaptron",params=dict(regions="chr14:100734429-100734731",exact=0),timeout=90)
q.raise_for_status()
j=pd.read_table(io.BytesIO(q.content))
for n in [219,225,303]:
    row=j[(j.start==100734429)&(j.end==100734428+n)&(j.strand=="+")].squeeze()
    counts={int(k):int(v) for term in row.samples.strip(",").split(",") for k,v in [term.split(":")]}
    assert sum(counts.values())==row.coverage_sum and len(counts)==row.samples_count and set(counts)<=set(meta.index)
    meta[str(n)]=pd.Series(counts).reindex(meta.index).fillna(0).astype(int)
g=meta.groupby(["SMTSD","SUBJID"])[["219","225","303"]].sum()
g["three"]=g.sum(axis=1)
g["percent303"]=100*g["303"]/g.three.replace(0,float("nan"))
g.to_csv(root/"fetal_dlk1_gtex_membrane_donors.tsv.gz",sep="\t")
out=[]
for tissue,t in g.groupby(level=0):
    eligible=t[t.three>=10]
    out.append(dict(tissue=tissue,donors=len(t),positive303=(t["303"]>0).sum(),at_least3=(t["303"]>=3).sum(),reads303=t["303"].sum(),reads219=t["219"].sum(),reads225=t["225"].sum(),eligible=len(eligible),median303_pct=eligible.percent303.median()))
summary=pd.DataFrame(out).sort_values("reads303",ascending=False)
summary.to_csv(root/"fetal_dlk1_gtex_membrane_tissues.tsv",sep="\t",index=False)
print(summary.head(12).to_string(index=False))
print(summary[summary.tissue.str.contains("Hippocampus|Hypothalamus")].to_string(index=False))
