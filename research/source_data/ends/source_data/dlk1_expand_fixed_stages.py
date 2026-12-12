"""Extend the descriptive fixed-CpG stage panel without pairing different biosamples."""
from pathlib import Path
import numpy as np
import pandas as pd
here=Path(__file__).resolve().parent
project=next(p for p in here.parents if (p/"metadata/files.tsv").is_file())
r=pd.read_table(here/"dlk1_prenatal_inventory_audit.tsv")
selected=r[(~r.original_panel)&r.strain.eq("B6NCrl")&r.age.eq(14.5)]
mapping=pd.read_table(project/"analysis/tissue_switches/daily_buffering_e145_runs.tsv").drop_duplicates(["biosample","rail_id"])
m=mapping[mapping.biosample.isin(selected.biosample)].set_index("rail_id").biosample
raw=pd.read_table(here/"dlk1_missing_junctions_snaptron.tsv")
counts=[]
for row in raw.query("strand=='+' and start==109459893").itertuples():
    for item in row.samples.strip(",").split(","):
        rail,n=map(int,item.split(":"))
        if rail in m:counts.append((m[rail],n,n if row.end==109460111 else 0))
edges=pd.DataFrame(counts,columns=["biosample","reads","C"]).groupby("biosample").sum()
new=selected[["biosample","tissue","age"]].merge(edges,on="biosample",validate="one_to_one")
assert len(new)==14
w=pd.read_table(here/"dlk1_E145_cpg_audit.tsv")
w=w[w.tissue.isin(new.tissue)].rename(columns={"denominator":"depth","percent":"methylation"}).assign(age=14.5)
assert not set(w.biosample)&set(new.biosample)
extra=pd.concat([new,w],ignore_index=True)
extra.to_csv(here/"dlk1_E145_added_fixed_specimens.tsv",sep="\t",index=False)
old=pd.read_table(here/"fetal_fixed_cpg_specimens.tsv")
samples=pd.concat([old,extra],ignore_index=True)
samples["usage"]=100*samples.C/samples.reads
samples.to_csv(here/"dlk1_expanded_fixed_specimens.tsv",sep="\t",index=False)
g=samples.groupby(["tissue","age"])
assert g.usage.count().eq(2).all() and g.methylation.count().eq(2).all()
stage=g.agg(cpg=("methylation","mean"),rna=("usage","mean"),depth=("reads","min"),wgbs=("depth","min")).reset_index()
a=stage.merge(stage.assign(age=stage.age-1),on=["tissue","age"],suffixes=("_early","_late")).rename(columns={"age":"start"})
for col in ["cpg","rna"]:a[col]=a[col+"_late"]-a[col+"_early"]
a["depth"]=np.minimum(a.depth_early,a.depth_late)
a.to_csv(here/"dlk1_expanded_fixed_intervals.tsv",sep="\t",index=False)
for d in [0,20]:
 non=a[(~a.tissue.isin(["midbrain","hindbrain"]))&(a.depth>=d)]
 print(d,len(non),(non.cpg*non.rna>0).sum())
