"""Verify the M21-linked Tjp2 junctions in the two E16.5 intestine ENCODE alignments."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import re
import subprocess
import sys
import tempfile
import pandas as pd
import requests

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from wgbs_fragments import RemoteBam

exp="ENCSR848GST"
resp=requests.get(f"https://www.encodeproject.org/experiments/{exp}/",params={"format":"json"},timeout=45)
resp.raise_for_status()
files=[f for f in resp.json()["files"] if f["file_format"]=="bam" and f["output_type"]=="alignments"
       and f["status"]=="released" and f["assembly"]=="mm10" and any("ENCODE4" in a.get("title","") and
       "M21" in a.get("title","") and a.get("status")=="released" for a in f.get("analyses",[]))]
assert sorted(f["biological_replicates"] for f in files)==[[1],[2]]
edges=[(24095585,24096583),(24095591,24096583),(24193830,24224850),(24138833,24224850)]
def count(item):
    f,start=item
    url=f["cloud_metadata"]["url"]
    remote=RemoteBam(url,f["file_size"])
    try:blob=remote.slice("chr19",start-1500,start+300)
    finally:remote.session.close()
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"locus.bam"
        path.write_bytes(blob)
        linux="/mnt/"+path.drive[0].lower()+path.as_posix()[2:]
        sam=subprocess.check_output(["wsl","-d","Ubuntu","--","samtools","view",linux],encoding="utf8")
    matches={edge:set() for edge in edges if abs(edge[0]-start)<10}
    for line in sam.splitlines():
        q,flag,ch,pos,qual,cigar,*_=line.split("\t")
        flag=int(flag)
        if ch!="chr19" or flag&0xf04 or int(qual)<30 or (flag&1 and not flag&2):continue
        p=int(pos)
        ops=[(int(n),op) for n,op in re.findall(r"(\d+)([MIDNSHP=X])",cigar)]
        for i,(n,op) in enumerate(ops):
            edge=(p,p+n-1)
            if op=="N" and edge in matches and 0<i<len(ops)-1 and all(m>=8 and t in "M=X" for m,t in (ops[i-1],ops[i+1])):
                matches[edge].add(q)
            if op in "MDN=X":p+=n
    return [[f["accession"],url,f["biological_replicates"][0],*edge,len(q)] for edge,q in matches.items()]
with ThreadPoolExecutor(4) as pool:
    rows=[row for block in pool.map(count,[(f,a) for f in files for a in [24095585,24193830,24138833]]) for row in block]
t=pd.DataFrame(rows,columns="bam url replicate start end fragments".split())
t.to_csv(root/"fetal_tjp2_bam.tsv",sep="\t",index=False)
print(t.drop(columns="url").to_string(index=False))
