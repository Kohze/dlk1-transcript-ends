"""Retest donor CpGs chosen solely from baseline Auclair methylation and embryo RNA coverage."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import fsspec
import pybigtools
root=Path(__file__).resolve().parent
a=pd.read_table(root/"fetal_limb_donor_boundary_rrbs.tsv.gz")
focal=a.query("chrom=='chr12' and pos==109459830").iloc[0]
panel=a[((a.chrom!="chr12")&((a.wt-focal.wt).abs()<=.05))|((a.chrom=="chr12")&(a.pos==focal.pos))].copy()
assert len(panel)==21
meta=pd.read_table(root/"fetal_limb_dnmt3b_tracks.tsv").query("study=='GSE185765'").drop_duplicates("gsm")
def one(r):
    vals=[]
    with fsspec.open(r.url,"rb",block_size=131072).open() as remote, pybigtools.open(remote) as track:
        for x in panel.itertuples():
            rows=list(track.records(x.chrom,x.pos,x.pos+1) or [])
            assert len(rows)<=1
            vals.append(float(rows[0][2]) if rows else np.nan)
    return r.gsm,vals
with ThreadPoolExecutor(4) as pool:
    for gsm,vals in pool.map(one,meta.itertuples()):panel[gsm]=vals
wt=meta[~meta.url.str.contains("3BKO")].gsm.tolist()
ko=meta[meta.url.str.contains("3BKO")].gsm.tolist()
panel["ringel_drop"]=panel[wt].mean(axis=1,skipna=False)-panel[ko].mean(axis=1,skipna=False)
panel["ringel_separation"]=panel[wt].min(axis=1,skipna=False)-panel[ko].max(axis=1,skipna=False)
panel.to_csv(root/"fetal_limb_donor_boundary_independent_panel.tsv",sep="\t",index=False)
print(panel[["chrom","pos","drop","ringel_drop","ringel_separation"]].round(3).to_string(index=False))

# GENCODE M21 gene bodies resolve the names of the small comparison panel.
import re
names=[[] for _ in range(len(panel))]
groups={ch:g.index.to_numpy() for ch,g in panel.reset_index(drop=True).groupby("chrom")}
positions=panel.pos.to_numpy()
strands=panel.strand.to_numpy()
with (root.parent/"heart_reference/genes.gtf").open(encoding="utf-8") as gtf:
    for line in gtf:
        if "\tgene\t" not in line:continue
        ch,_,_,left,right,_,sg,_,attr=line.split("\t")
        if ch not in groups:continue
        ix=groups[ch]
        for j in ix[(positions[ix]>=int(left)-1)&(positions[ix]<int(right))&(strands[ix]==sg)]:
            names[j].append(re.search('gene_name "([^"]+)',attr)[1])
panel["gene"]=[",".join(x) for x in names]
panel.to_csv(root/"fetal_limb_donor_boundary_genes.tsv",sep="\t",index=False)
