"""Compare all eligible terminal acceptor pairs in the eight Dlk1 libraries."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from io import StringIO
import gzip
import re
import sys
import numpy as np
import pandas as pd
import requests

root=Path(__file__).resolve().parent
panel=pd.read_table(root/"fetal_six_base_candidates.tsv")
libs=pd.read_table(root.parent/"dlk1_bam_sources.tsv")
manifest=pd.read_table(root.parent/"dlk1_encode_junctions.tsv.gz")[["rail_id","file_accession"]].drop_duplicates()
expanded="--all-fetal" in sys.argv
if expanded:
    sys.path.insert(0,str(root.parent))
    from dlk1_analysis import fetch_runs
    runs=fetch_runs()
    libs=runs[["file_accession","age","tissue"]].drop_duplicates()
    manifest=runs[["rail_id","file_accession"]]
else:manifest=manifest[manifest.file_accession.isin(libs.file_accession)]
assert manifest.rail_id.is_unique and manifest.file_accession.nunique()==(112 if expanded else 8)
chains=defaultdict(list)
tx_genes={}
with gzip.open(root.parent/"heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz","rt") as gtf:
    gids=set(panel.gid)
    for line in gtf:
        if "\texon\t" not in line:continue
        fields=line.split("\t")
        gid=re.search('gene_id "([^"]+)"',fields[8])[1]
        if gid in gids:
            tx=re.search('transcript_id "([^"]+)"',fields[8])[1]
            chains[tx].append((int(fields[3]),int(fields[4])))
            tx_genes[tx]=gid
route_rows=[]
for row in panel.itertuples():
    for tx,chain in chains.items():
        if tx_genes[tx]!=row.gid:continue
        seq=sorted(chain)
        edges={(a[1]+1,b[0]-1) for a,b in zip(seq,seq[1:])}
        for label,acc in [("low",row.low),("high",row.high)]:
            if tuple(sorted((acc,row.donor))) in edges:route_rows.append([row.gene,tx,label])
routes=pd.DataFrame(route_rows,columns=["gene","transcript_id","route"])
assert routes.transcript_id.is_unique
routes.to_csv(root/"fetal_six_base_panel_routes.tsv",sep="\t",index=False)
def junctions(row):
    p=dict(regions=f"{row.chrom}:{row.donor}-{row.donor}",fields="chromosome,start,end,strand,samples",
           sids=",".join(manifest.rail_id.astype(str)))
    response=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params=p,timeout=90)
    response.raise_for_status()
    data=pd.read_table(StringIO(response.text))
    result=[]
    for label,acc in [("low",row.low),("high",row.high)]:
        a,b=sorted((row.donor,acc))
        match=data[(data.chromosome==row.chrom)&(data.start==a)&(data.end==b)&(data.strand==row.strand)]
        assert len(match)<=1
        reads={}
        for s in match.samples:
            reads.update(dict(tuple(map(int,pair.split(":"))) for pair in s.strip(",").split(",") if pair))
        v=manifest.assign(reads=manifest.rail_id.map(reads).fillna(0).astype(int))
        result.append(v.groupby("file_accession").reads.sum().rename(label+"_reads"))
    return pd.concat(result,axis=1).reset_index().assign(gene=row.gene)
with ThreadPoolExecutor(4) as pool:
    counts=pd.concat(pool.map(junctions,panel.itertuples()))
rows=[]
for lib in libs.itertuples():
    path,=root.parents[2].glob(f"{lib.tissue.replace(' ','_')}/E{lib.age}/polyA_plus_RNA-seq/{lib.file_accession}.tsv")
    quant=pd.read_table(path,usecols=["transcript_id","TPM"],dtype={"transcript_id":str})
    q=routes.merge(quant,on="transcript_id",validate="one_to_one")
    assert len(q)==len(routes)
    rows.append(q.groupby(["gene","route"]).TPM.sum().unstack().add_suffix("_tpm").reset_index().assign(file_accession=lib.file_accession))
t=counts.merge(pd.concat(rows),validate="one_to_one").merge(libs[["file_accession","age","tissue"]],validate="many_to_one")
t["total"]=t.high_reads+t.low_reads
t["junction_pct"]=100*t.high_reads/t.total.replace(0,np.nan)
t["tpm_pct"]=100*t.high_tpm/(t.high_tpm+t.low_tpm).replace(0,np.nan)
t["error_pp"]=t.tpm_pct-t.junction_pct
t.to_csv(root/("fetal_six_base_expanded.tsv" if expanded else "fetal_six_base_panel.tsv"),sep="\t",index=False)
print(t[t.total>=20].groupby("gene").agg(n=("total","size"),lo=("junction_pct","min"),hi=("junction_pct","max"),min_error=("error_pp","min"),max_error=("error_pp","max")).round(1))
