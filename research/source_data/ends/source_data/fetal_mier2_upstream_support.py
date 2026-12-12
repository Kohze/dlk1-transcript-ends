"""Compare the upstream choice on the main Mier2 short model with the local six-base choice."""
from io import StringIO
from pathlib import Path
import pandas as pd
import requests
root=Path(__file__).resolve().parent
s=pd.read_table(root/"fetal_mier2_model_sensitivity.tsv")
old=pd.read_table(root.parents[1]/"cpg_switches/recount3_samples.tsv")
new=pd.read_table(root.parent/"conserved_dnmt_e145_runs.tsv")
runs=pd.concat([old,new])[["biosample","rail_id"]].drop_duplicates()
meta=pd.read_table(root.parents[2]/"metadata/files.tsv",low_memory=False)
m=s[["file_accession"]].merge(meta[["file_accession","biosample"]],validate="one_to_one").merge(runs,validate="one_to_many")
assert set(m.file_accession)==set(s.file_accession) and m.rail_id.is_unique
edges={(79550407,79554545):"upstream_short",(79550407,79555073):"upstream_long",(79548904,79549183):"low",(79548910,79549183):"high"}
query=dict(regions=",".join(f"chr10:{a}-{b}" for a,b in edges),exact=1,fields="chromosome,start,end,strand,samples",sids=",".join(map(str,m.rail_id)))
r=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params=query,timeout=60)
r.raise_for_status()
hits=pd.read_csv(StringIO(r.text),sep="\t").query("strand=='-'")
assert set(zip(hits.start,hits.end))==set(edges)
for row in hits.itertuples():
    counts=dict(tuple(map(int,x.split(":"))) for x in row.samples.strip(",").split(","))
    m[edges[row.start,row.end]]=m.rail_id.map(counts).fillna(0).astype(int)
samples=m.groupby("file_accession")[list(edges.values())].sum().join(s.set_index("file_accession"))
assert ((100*samples.high/(samples.low+samples.high)-samples.junction_pct).abs()<1e-8).all()
samples.to_csv(root/"fetal_mier2_upstream_support.tsv",sep="\t")
print(samples[list(edges.values())].sum())
print("upstream short absent",sum(samples.upstream_short==0),"upstream long >=20",sum(samples.upstream_long>=20))
print("Median upstream short pct:",(100*samples.upstream_short/(samples.upstream_short+samples.upstream_long)).median())
