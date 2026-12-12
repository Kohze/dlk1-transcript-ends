"""Measure limb RNA at exonic positions assigned to a single gene in the Dlk1-Dio3 domain."""
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
from pathlib import Path
import re
import fsspec
import numpy as np
import pandas as pd
import pybigtools

root=Path(__file__).resolve().parent
genes=["Dlk1","Meg3","Rtl1","Rian","Mirg","Dio3","Dio3os"]
bed=root/"fetal_limb_domain_exons.tsv"
if not bed.exists():
    lo=109450000
    hi=110284000
    annotations={}
    with (root.parent/"heart_reference/genes.gtf").open("rb") as f:
        for line in f:
            if not line.startswith(b"chr12\t"):continue
            columns=line.split(b"\t")
            if columns[2]!=b"exon":continue
            start,end=int(columns[3])-1,int(columns[4])
            if end<=lo or start>=hi:continue
            name=re.search(rb'gene_name "([^"]+)',columns[8])[1].decode()
            annotations.setdefault(name,set()).update(range(max(lo,start),min(hi,end)))
    records=[]
    for gene in genes:
        mask=annotations[gene].difference(*(v for k,v in annotations.items() if k!=gene))
        for _,group in groupby(enumerate(sorted(mask)),key=lambda t:t[1]-t[0]):
            positions=[pos for i,pos in group]
            records.append(dict(gene=gene,start=positions[0],end=positions[-1]+1))
    pd.DataFrame(records).to_csv(bed,sep="\t",index=False)
regions=pd.read_table(bed)
sources=pd.read_table(root/"fetal_limb_rna_coverage.tsv").query("gene=='Dlk1'")
def extract(r):
    out=[]
    with fsspec.open(r.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        for gene,g in regions.groupby("gene"):
            records=list(track.records("chr12",int(g.start.min()),int(g.end.max())))
            area=0.
            if records:
                left,right,values=np.array(records).T
                for a,b in zip(g.start,g.end):
                    area+=np.maximum(0,np.minimum(b,right)-np.maximum(a,left))@values
            out.append(dict(gsm=r.gsm,genotype=r.genotype,rep=r.rep,gene=gene,
                            bases=(g.end-g.start).sum(),mean_exonic=area/(g.end-g.start).sum()))
    return out
with ThreadPoolExecutor(8) as pool:
    coverage=pd.DataFrame([v for rows in pool.map(extract,sources.itertuples()) for v in rows])
coverage.to_csv(root/"fetal_limb_domain_rna.tsv",index=False,sep="\t")
means=coverage.groupby(["genotype","gene"]).mean_exonic.mean().unstack()
print(means.round(4))
print((means.loc["deltaDNMT3B"]/means.loc["wt"]).round(3))
