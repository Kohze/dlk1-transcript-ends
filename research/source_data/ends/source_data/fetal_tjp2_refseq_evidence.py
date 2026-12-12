"""Trace RefSeq exon-combination evidence to its deposited sample."""
from pathlib import Path
import re
import time
import xml.etree.ElementTree as ET
import pandas as pd
import requests

root=Path(__file__).resolve().parent
base="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def get(api,params):
    for delay in (.5,2,6):
        time.sleep(delay)
        r=requests.get(base+api,params=params,timeout=45)
        if r.status_code!=429:break
    r.raise_for_status()
    return r
rows=[]
for acc in ["NM_001376368.1","NM_001360392.1"]:
    gb=get("efetch.fcgi",dict(db="nuccore",id=acc,rettype="gb",retmode="text")).text
    data=gb.split("Transcript exon combination ::")[1].split("[ECO:")[0]
    for spot in re.findall(r"SRR\d+\.\d+\.\d+",data):
        run=spot.split(".")[0]
        ids=get("esearch.fcgi",dict(db="sra",term=run,retmode="json")).json()["esearchresult"]["idlist"]
        assert len(ids)==1
        x=ET.fromstring(get("efetch.fcgi",dict(db="sra",id=ids[0],rettype="full")).content)
        p,=x.findall("EXPERIMENT_PACKAGE")
        assert run in [a.get("accession") for a in p.findall("RUN_SET/RUN")]
        tags={s.findtext("TAG"):s.findtext("VALUE") for s in p.findall("SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE")}
        rows.append([acc,spot,run,p.find("SAMPLE").get("accession"),tags["tissue"],tags["age"],p.findtext("EXPERIMENT/TITLE")])
t=pd.DataFrame(rows,columns="refseq cited_spot run sample tissue age title".split())
t.to_csv(root/"fetal_tjp2_refseq_evidence.tsv",sep="\t",index=False)
print(t.to_string(index=False))
