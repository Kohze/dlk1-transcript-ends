"""Characterize maintenance and de novo methylation at Dlk1-Dio3 in E8.5 whole embryos."""
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import re
import sys
import requests
import pandas as pd
import numpy as np
import fsspec
import pybigtools
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from fn1_embryonic_dnmt_methylomes import read_raw_tiles

url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130735/soft/GSE130735_family.soft.gz"
r=requests.get(url,timeout=60)
r.raise_for_status()
jobs=[]
for b in gzip.decompress(r.content).decode().split("^SAMPLE = ")[1:]:
    title=re.search(r"!Sample_title = (.+)",b)[1].strip()
    if not title.startswith(("RNA-seq_","WGBS_")):continue
    for url in re.findall(r"!Sample_supplementary_file_\d+ = (\S+)",b):
        if not url.endswith((".igv.tdf",".bw")):continue
        jobs.append(dict(gsm=b.splitlines()[0],title=title,group=title.split("_")[1],
                         assay=title.split("_")[0],url=url.replace("ftp://","https://")))
meta=pd.DataFrame(jobs)
meta.to_csv(root/"fetal_dahlet_embryo_sources.tsv",sep="\t",index=False)
regions=pd.read_table(root/"fetal_limb_domain_exons.tsv")
existing=pd.read_table(root/"fetal_limb_rna_domain_methylation.tsv").query("study=='GSE185765'")
sites=existing.groupby(["region","pos0"]).gsm.nunique().eq(4)
sites=sites[sites].reset_index()[["region","pos0"]]
def methyl(r):
    v=read_raw_tiles(r.url,set(sites.pos0),"chr12")
    return sites.assign(gsm=r.gsm,group=r.group,pct=sites.pos0.map(v))
def rna(r):
    rows=[]
    with fsspec.open(r.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        for gene,g in regions.groupby("gene"):
            records=list(track.records("chr12",int(g.start.min()),int(g.end.max())))
            area=0.
            if records:
                left,right,values=np.array(records).T
                for a,b in zip(g.start,g.end):area+=np.maximum(0,np.minimum(b,right)-np.maximum(a,left))@np.abs(values)
            rows.append(dict(gsm=r.gsm,group=r.group,gene=gene,strand_track=r.url.split(".")[-2],coverage=area/(g.end-g.start).sum()))
    return rows
if __name__=="__main__":
    with ThreadPoolExecutor(8) as ex:
        m=pd.concat(ex.map(methyl,meta.query("assay=='WGBS'").itertuples()))
        m.to_csv(root/"fetal_dahlet_embryo_dmr.tsv",sep="\t",index=False)
        print(m.query("pos0==109459830").to_string(index=False),flush=True)
        a=pd.DataFrame(v for rows in ex.map(rna,meta.query("assay=='RNA-seq'").itertuples()) for v in rows)
    a.to_csv(root/"fetal_dahlet_embryo_domain_rna.tsv",sep="\t",index=False)
    print(a.groupby(["group","gsm","gene"]).coverage.sum().groupby(["group","gene"]).mean().unstack().round(2))
