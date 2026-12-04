"""Diagnose Mier2's six-base acceptor discrepancy in the fixed comparison panel."""
from pathlib import Path
import gzip
import re
import subprocess
from io import StringIO
import pandas as pd

root=Path(__file__).resolve().parent
base=root.parents[2]
panel=pd.read_table(root/"fetal_six_base_expanded.tsv").query("total>=20 and tpm_pct==tpm_pct").copy()
panel["gap"]=(panel.tpm_pct-panel.junction_pct).abs()
panel["attenuated"]=(panel.tpm_pct-50).abs()<(panel.junction_pct-50).abs()
print(panel[panel.gap>10].groupby("gene").attenuated.agg(["sum","count"]))
t=panel.query("gene=='Mier2'").copy()
routes=pd.read_table(root/"fetal_six_base_panel_routes.tsv").query("gene=='Mier2'").set_index("transcript_id")
exons={}
for line in gzip.open(root.parent/"heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz","rt"):
    if 'gene_name "Mier2"' not in line or "\texon\t" not in line:continue
    tx=re.search('transcript_id "([^"]+)',line)[1]
    if tx in routes.index:exons.setdefault(tx,[]).append(tuple(map(int,line.split("\t")[3:5])))
libmeta=pd.read_table(base/"metadata/files.tsv",low_memory=False).set_index("file_accession")
paths=[base/libmeta.loc[f,"relative_path"] for f in t.file_accession]
header=paths[0].open().readline().strip().split("\t")
res=subprocess.run(["rg","--with-filename","--no-heading","--color","never","-F","ENSMUSG00000042570.14",*map(str,paths)],capture_output=True,check=True)
rows=[]
for line in res.stdout.decode().splitlines():
    path,line=line.rsplit(".tsv:",1)
    row=dict(zip(header,line.split("\t")))
    tx=row["transcript_id"]
    if tx in routes.index:
        rows.append((Path(path).name,tx,routes.loc[tx,"route"],len(exons[tx]),float(row["TPM"]),float(row["expected_count"]),float(row["effective_length"])))
q=pd.DataFrame(rows,columns="file_accession transcript route exons tpm expected_count effective_length".split())
assert len(q)==len(t)*len(routes) and not q.duplicated(["file_accession","transcript"]).any()
q.to_csv(root/"fetal_mier2_route_allocations.tsv",sep="\t",index=False)
out=t.set_index("file_accession")[["tissue","age","total","junction_pct","tpm_pct"]].copy()
for name,sub in [("all",q),("long",q[q.exons==14]),("short",q[q.exons<14])]:
    for value in ["tpm","expected_count"]:
        v=sub.pivot_table(index="file_accession",columns="route",values=value,aggfunc="sum")
        out[name+"_"+value+"_high_pct"]=100*v.high/(v.high+v.low)
    amount=sub.groupby("file_accession").tpm.sum()
    out[name+"_tpm"]=amount
assert (out.all_tpm_high_pct-out.tpm_pct).abs().max()<1e-8
out["short_pct_total_tpm"]=100*out.short_tpm/out.all_tpm
out.to_csv(root/"fetal_mier2_model_sensitivity.tsv",sep="\t")
print(out.median(numeric_only=True).round(2))
for k in ["all_tpm_high_pct","all_expected_count_high_pct","long_tpm_high_pct","short_tpm_high_pct"]:
    diff=(out[k]-out.junction_pct).abs()
    print(k,"valid",diff.count(),"mae",diff.mean(),"over ten",diff.gt(10).sum())
print(q.groupby(["transcript","route","exons"])[["tpm","expected_count","effective_length"]].median().round(1))
