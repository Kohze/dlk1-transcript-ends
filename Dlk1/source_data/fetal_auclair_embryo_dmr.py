"""Protection at the limb-nominated DMR CpGs in the E8.5 Auclair allelic series."""
import gzip
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import requests

root=Path(__file__).resolve().parent
url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60334/soft/GSE60334_family.soft.gz"
r=requests.get(url,timeout=60)
r.raise_for_status()
samples=[]
for b in gzip.decompress(r.content).decode().split("^SAMPLE = ")[1:]:
    title=re.search(r"!Sample_title = (.+)",b)[1].strip()
    match=re.fullmatch(r"RRBS E8.5_(WT|3AKO|3BKO)-Rep(\d)",title)
    if not match:continue
    assert "Genome_build: mm10" in b
    samples.append(dict(gsm=b.splitlines()[0],group=match[1],rep=int(match[2]),
                        sex=re.search(r"gender: (.+)",b)[1].strip(),
                        url=re.search(r"!Sample_supplementary_file_1 = (.+)",b)[1].strip().replace("ftp://","https://")))
limb=pd.read_table(root/"fetal_limb_rna_domain_methylation.tsv")
x=limb[(limb.region=="Dlk1")&limb.study.isin(["GSE185765","GSE60334"])]
sites={int(i):"Dlk1" for i in x.pivot(index="pos0",columns="gsm",values="value").dropna().index}
sites.update({109541296:"Gtl2",109541298:"Gtl2"})
def extract(sample):
    obs={}
    with requests.get(sample["url"],stream=True,timeout=90) as r:
        r.raise_for_status()
        with gzip.GzipFile(fileobj=r.raw) as f:
            for line in f:
                if not line.startswith((b"chr12\t10945",b"chr12\t10954")):continue
                _,start,end,typ,v=line.split()
                if int(start) in sites and typ==b"CG":obs[int(start)]=float(v)
    return [dict(**sample,region=label,pos0=p,protection=obs.get(p)) for p,label in sites.items()]
with ThreadPoolExecutor(7) as ex:out=pd.DataFrame(row for rows in ex.map(extract,samples) for row in rows)
out.to_csv(root/"fetal_auclair_embryo_dmr.tsv",sep="\t",index=False)
print(out.pivot(index=["group","rep","sex"],columns=["region","pos0"],values="protection").to_string())
