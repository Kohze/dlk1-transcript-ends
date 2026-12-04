"""Verify linked junctions directly in original hippocampal PacBio sequences."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import hashlib
import pandas as pd
import requests

root=Path(__file__).resolve().parent
cache=root.parents[2]/"analysis_cache/tjp2_long_reads"
cache.mkdir(exist_ok=True,parents=True)
probes=pd.read_table(root/"fetal_tjp2_refseq_probes.tsv").drop_duplicates("junction").set_index("junction").probe
queries={s:{k:(v if s=="+" else v.translate(str.maketrans("ACGT","TGCA"))[::-1]).encode()
            for k,v in probes.items()} for s in ["+","-"]}
def metadata(acc):
    r=requests.get(f"https://www.encodeproject.org/files/{acc}/?format=json",timeout=60)
    r.raise_for_status()
    return r.json()
def scan(row):
    j=metadata(row.bam)
    exp=requests.get(f"https://www.encodeproject.org/experiments/{row.experiment}/?format=json",timeout=45)
    exp.raise_for_status()
    fq,=[f for f in exp.json()["files"] if f["status"]=="released" and f["file_format"]=="fastq" and f["biological_replicates"]==j["biological_replicates"]]
    parent,=[v.split("/")[2] for v in j["derived_from"] if v.startswith("/files/ENCFF")]
    assert fq["@id"] in metadata(parent)["derived_from"]
    path=cache/(fq["accession"]+".fastq.gz")
    if not path.exists():
        tmp=path.with_suffix(".part")
        with requests.get(fq["cloud_metadata"]["url"],stream=True,timeout=300) as r,tmp.open("wb") as dest:
            r.raise_for_status()
            for chunk in r.iter_content(2**20):dest.write(chunk)
        assert tmp.stat().st_size==fq["file_size"]
        tmp.replace(path)
    with path.open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()==fq["md5sum"]
    hits=[]
    with gzip.open(path,"rb") as f:
        for header in f:
            seq=f.readline().strip()
            plus=f.readline()
            qual=f.readline().strip()
            assert header.startswith(b"@") and plus.startswith(b"+") and len(qual)==len(seq)
            for strand,qs in queries.items():
                u=[(k,seq.find(q)) for k,q in qs.items() if k.startswith("U") and q in seq]
                if not u:continue
                t=[(k,seq.find(q)) for k,q in qs.items() if k.startswith("T") and q in seq]
                if len(u)==len(t)==1 and (t[0][1]-u[0][1])*(1 if strand=="+" else -1)>0:
                    hits.append([row.bam,row.biosample,fq["accession"],fq["md5sum"],header[1:].split()[0].decode(),
                                 strand,u[0][0],t[0][0],u[0][1],t[0][1],seq.decode()])
    print(row.bam,len(hits),flush=True)
    return hits
src=pd.read_table(root/"fetal_tjp2_longread_candidates.tsv")
group=src.groupby(["tissue","stage"]).reads.sum().idxmax()
use=src[(src.tissue==group[0])&(src.stage==group[1])]
with ThreadPoolExecutor(4) as pool:
    rows=[r for g in pool.map(scan,use.itertuples()) for r in g]
t=pd.DataFrame(rows,columns="bam biosample fastq md5 read orientation upstream terminal u_offset0 t_offset0 sequence".split())
t.to_csv(root/"fetal_tjp2_longread_fastq.tsv.gz",sep="\t",index=False)
