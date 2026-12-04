"""Audit E11.5 limb CpG measurements and both deposited sources of genotype labels."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import re
import fsspec
import pandas as pd
import pybigtools
import requests

root=Path(__file__).resolve().parent
sites=sorted(pd.read_table(root/"fetal_region_cpg_specimens.tsv.gz").reference_C.unique())
samples=[]
for study in ["GSE60334","GSE185765"]:
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{study[:-3]}nnn/{study}/soft/{study}_family.soft.gz"
    response=requests.get(url,timeout=60)
    response.raise_for_status()
    for doc in gzip.decompress(response.content).decode().split("^SAMPLE = ")[1:]:
        title=re.search(r"!Sample_title = (.+)",doc)[1].strip()
        if not (re.fullmatch(r"RRBS E11\.5_(WT|3BKO)-Rep\d",title) or title.startswith("WGBS__limb_E115_")):continue
        assert "mm10" in doc
        file=re.search(r"!Sample_supplementary_file_1 = (\S+)",doc)[1].replace("ftp://","https://")
        samples.append(dict(study=study,gsm=doc.splitlines()[0],title=title,url=file))
assert len(samples)==8
def extract(s):
    values={}
    if s["study"]=="GSE60334":
        with requests.get(s["url"],stream=True,timeout=80) as r:
            r.raise_for_status()
            with gzip.GzipFile(fileobj=r.raw) as reader:
                for line in reader:
                    if not line.startswith(b"chr12\t1094"):continue
                    chrom,pos,end,feature,value=line.split()
                    pos=int(pos)
                    if pos in sites:
                        assert int(end)==pos+1 and feature==b"CG"
                        values[pos]=float(value)
    else:
        with fsspec.open(s["url"],"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
            records=list(track.records("chr12",min(sites)-2,max(sites)+3))
            print(s["gsm"],records[:5],flush=True)
            for start,end,value in records:
                for site in sites:
                    if start<=site<end:
                        assert site not in values
                        values[site]=value
    return [dict(**s,pos0=site,value=values.get(site)) for site in sites]
with ThreadPoolExecutor(8) as pool:
    out=pd.DataFrame([v for rows in pool.map(extract,samples) for v in rows])
out.to_csv(root/"fetal_limb_dnmt3b_tracks.tsv",sep="\t",index=False)
print(out[out.pos0.isin([109459987,109460006,109460017,109460047,109460107])].pivot(index="gsm",columns="pos0",values="value"))
