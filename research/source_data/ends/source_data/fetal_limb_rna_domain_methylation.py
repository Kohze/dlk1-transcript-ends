"""Compare the published Dlk1, intergenic and Gtl2 DMR windows in the same limb methylomes."""
from pathlib import Path
import gzip
import re
import requests
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import fsspec
import pybigtools

root=Path(__file__).resolve().parent
sources=pd.read_table(root/"fetal_limb_dnmt3b_tracks.tsv").drop_duplicates("gsm")
# Published NC_000078.6 inclusive coordinates, Guntrum et al. Figure 1.
windows={"Dlk1":(109459709,109459865),"IG":(109528345,109528471),"Gtl2":(109541256,109541776)}
rows=[]
for r in sources.query("study=='GSE185765'").itertuples():
    with fsspec.open(r.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        for name,(left,right) in windows.items():
            for a,b,v in track.records("chr12",left-1,right):
                if a<left-1 or b>right:continue
                rows.append(dict(region=name,gsm=r.gsm,pos0=a,filename_genotype="KO" if "3BKO" in r.url else "WT",value=v))
def rrbs(r):
    hits=[]
    with requests.get(r.url,stream=True,timeout=80) as response:
        response.raise_for_status()
        with gzip.GzipFile(fileobj=response.raw) as stream:
            for line in stream:
                if not line.startswith((b"chr12\t10945",b"chr12\t10952",b"chr12\t10954")):continue
                _,start,end,feature,value=line.split()
                for name,(left,right) in windows.items():
                    if left-1<=int(start) and int(end)<=right and feature==b"CG":
                        hits.append(dict(region=name,gsm=r.gsm,pos0=int(start),
                                         filename_genotype="KO" if "3BKO" in r.url else "WT",value=float(value)))
    return hits
with ThreadPoolExecutor(4) as pool:
    rows.extend(v for hits in pool.map(rrbs,sources.query("study=='GSE60334'").itertuples()) for v in hits)
whole=root/'fetal_whole_dnmt3b_methylome_sources.tsv'
if not whole.exists():
    whole.write_bytes((root.parent/'dnmt3b_embryo_catalytic_methylomes.tsv').read_bytes())
for r in pd.read_table(whole).itertuples():
    with fsspec.open(r.url,'rb',block_size=131072).open() as stream, pybigtools.open(stream) as track:
        for name,(left,right) in windows.items():
            for a,b,v in track.records('chr12',left-1,right):
                if a<left-1 or b>right:continue
                rows.append(dict(region=name,gsm=r.gsm,pos0=a,filename_genotype=r.condition,value=v))
study_sources=pd.concat([sources[["study","gsm"]],pd.read_table(whole)[["gsm"]].assign(study="GSE132952")])
out=pd.DataFrame(rows).merge(study_sources,on="gsm",validate="many_to_one")
out.to_csv(root/"fetal_limb_rna_domain_methylation.tsv",sep="\t",index=False)
for (study,name),g in out.groupby(["study","region"]):
    x=g.pivot(index="pos0",columns="gsm",values="value").reindex(columns=study_sources.query("study==@study").gsm).dropna()
    print(study,name,len(x),(100*x.mean()).round(2).to_dict())
