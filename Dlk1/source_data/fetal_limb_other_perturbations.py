"""Compare the Dlk1 RNA signal in every deposited E11.5 limb RNA library from Ringel et al."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import re
import fsspec
import numpy as np
import pandas as pd
import pybigtools
import requests
root=Path(__file__).resolve().parent
url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185766/soft/GSE185766_family.soft.gz"
res=requests.get(url,timeout=60)
res.raise_for_status()
samples=[]
for b in gzip.decompress(res.content).decode().split("^SAMPLE = ")[1:]:
    title=re.search(r"!Sample_title = (.+)",b)[1].strip()
    match=re.fullmatch(r"RNA-seq__limb_E115_(.+?)_mouse_Rep-(\d+)",title)
    if not match:continue
    path=re.search(r"!Sample_supplementary_file_1 = (\S+)",b)[1].replace("ftp://","https://")
    group=match[1].replace("detla","delta")
    if group=="wt":group="WT-G4" if "wt-G4" in path else "WT-other"
    samples.append(dict(gsm=b.splitlines()[0],group=group,title=title,platform=re.search(r"!Sample_platform_id = (.+)",b)[1].strip(),url=path))
assert len(samples)==18
regions=pd.read_table(root/"fetal_limb_rna_exons.tsv")
common=pd.read_table(root/"fetal_limb_rna_shared_cds.tsv").assign(gene="Dlk1 common CDS",chrom="chr12")
meg=pd.read_table(root/"fetal_limb_domain_exons.tsv").query("gene=='Meg3'").assign(chrom="chr12")
markers=root/"fetal_limb_sex_marker_exons.tsv"
marker_genes=["Xist","Ddx3y","Uty","Kdm5d","Eif2s3y","Ddx3x","Kdm6a","Kdm5c","Eif2s3x","Prrx1","Sox9","Hoxd13","Fgf8","Pou5f1","Nanog"]
if not markers.exists() or set(pd.read_table(markers).gene)!=set(marker_genes):
    import subprocess
    rows=[]
    for gene in marker_genes:
        gtf=root.parent/"heart_reference/genes.gtf"
        lines=subprocess.check_output(["rg","-F",f'gene_name "{gene}"',str(gtf)],encoding="utf8")
        intervals=sorted({(ch,int(a)-1,int(b)) for line in lines.splitlines() for ch,_,kind,a,b,*rest in [line.split("\t")] if kind=="exon"})
        merged=[]
        for ch,a,b in intervals:
            if merged and merged[-1][0]==ch and a<=merged[-1][2]:merged[-1][2]=max(b,merged[-1][2])
            else:merged.append([ch,a,b])
        rows.extend([[gene,*x] for x in merged])
    pd.DataFrame(rows,columns=["gene","chrom","start","end"]).to_csv(markers,index=False,sep="\t")
regions=pd.concat([regions,common,meg,pd.read_table(markers)])
def measure(sample):
    rows=[]
    with fsspec.open(sample["url"],"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        for gene,g in regions.groupby("gene"):
            ch,=g.chrom.unique()
            records=list(track.records(ch,int(g.start.min()),int(g.end.max())))
            area=0.
            if records:
                left,right,v=np.array(records).T
                for a,b in zip(g.start,g.end):area+=np.maximum(0,np.minimum(right,b)-np.maximum(left,a))@v
            rows.append(dict(**sample,gene=gene,coverage=area/(g.end-g.start).sum()))
    return rows
with ThreadPoolExecutor(8) as pool:
    out=pd.DataFrame(r for rows in pool.map(measure,samples) for r in rows)
out.to_csv(root/"fetal_limb_other_perturbations.tsv",sep="\t",index=False)
orig=pd.read_table(root/"fetal_limb_rna_coverage.tsv").merge(out,on=["gsm","gene"],validate="one_to_one")
assert len(orig)==64
np.testing.assert_allclose(orig.mean_exonic,orig.coverage)
print(out.pivot(index=["group","gsm"],columns="gene",values="coverage")[["Dlk1 common CDS","Zfp42","Dnmt3b","Meg3"]].round(2).to_string())
