"""Measure limb RNA coverage over the union of annotated exons at Dlk1 and control genes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import re
import subprocess
import pandas as pd
import numpy as np
import requests
import fsspec
import pybigtools

root=Path(__file__).resolve().parent
genes=["Dlk1","Zfp42","Dnmt3b","Fat1","Triml2","Actb","Gapdh","Hprt"]
exon_file=root/"fetal_limb_rna_exons.tsv"
if not exon_file.exists():
    coords=[]
    for gene in genes:
        lines=subprocess.check_output(["rg","-F",f'gene_name "{gene}"',str(root.parent/"heart_reference/genes.gtf")]).decode()
        intervals=sorted({(ch,int(a)-1,int(b)) for line in lines.splitlines() for ch,_,kind,a,b,*rest in [line.split("\t")] if kind=="exon"})
        merged=[]
        for ch,a,b in intervals:
            if merged and merged[-1][0]==ch and a<=merged[-1][2]:merged[-1][2]=max(b,merged[-1][2])
            else:merged.append([ch,a,b])
        coords.extend([[gene,*x] for x in merged])
    pd.DataFrame(coords,columns=["gene","chrom","start","end"]).to_csv(exon_file,sep="\t",index=False)
exons=pd.read_table(exon_file)
meta=pd.read_table(root/"fetal_limb_rna_sources.tsv").drop_duplicates("gsm")
soft_url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185766/soft/GSE185766_family.soft.gz"
response=requests.get(soft_url,timeout=60)
response.raise_for_status()
urls={b.splitlines()[0]:re.search(r"!Sample_supplementary_file_1 = (\S+)",b)[1].replace("ftp://","https://") for b in gzip.decompress(response.content).decode().split("^SAMPLE = ")[1:] if "!Sample_supplementary_file_1 =" in b}
def one(s):
    out=[]
    with fsspec.open(urls[s.gsm],"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        for gene,g in exons.groupby("gene"):
            ch,=g.chrom.unique()
            intervals=list(track.records(ch,int(g.start.min()),int(g.end.max())))
            def exonic_bases_before(position):
                # Each merged interval contributes its length before the query base.
                return sum(np.clip(position-left,0,right-left) for left,right in zip(g.start,g.end))
            if intervals:
                starts,ends,values=np.array(intervals).T
                area=(exonic_bases_before(ends)-exonic_bases_before(starts))@values
            else:
                area=0.
            out.append(dict(gsm=s.gsm,genotype=s.genotype,rep=s.rep,gene=gene,mean_exonic=area/(g.end-g.start).sum(),url=urls[s.gsm]))
    return out
with ThreadPoolExecutor(8) as pool:
    x=pd.DataFrame([v for rows in pool.map(one,meta.itertuples()) for v in rows])
x.to_csv(root/"fetal_limb_rna_coverage.tsv",sep="\t",index=False)
t=x.pivot(index=["gsm","genotype"],columns="gene",values="mean_exonic")
print(t.round(3).to_string())
