"""Recover one incomplete archive mate from verified HTTP ranges and reconcile exact junction hits."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import hashlib
import re
import shutil
import subprocess
import time
import pandas as pd
import requests
root=Path(__file__).resolve().parent
cache=root/"ringel_fastq_scan"
def run(runid,mate):
    meta=pd.read_table(root/"fetal_limb_rna_sources.tsv")
    r=meta.query("run==@runid and mate==@mate").iloc[0]
    stage=cache/(runid+"_"+str(mate)+"_ranges");stage.mkdir(exist_ok=True)
    total=int(r["size"]);chunk=64<<20
    def fetch(start):
        end=min(total,start+chunk)-1
        p=stage/f"{start}.segment"
        if p.exists() and p.stat().st_size==end-start+1:return p
        for attempt in range(5):
            try:
                with requests.get(r.url,headers={"Range":f"bytes={start}-{end}"},stream=True,timeout=(15,100)) as response:
                    response.raise_for_status()
                    assert response.status_code==206 and response.headers["Content-Range"]==f"bytes {start}-{end}/{total}"
                    with p.with_suffix(".part").open("wb") as file:
                        for block in response.iter_content(2<<20):file.write(block)
                assert p.with_suffix(".part").stat().st_size==end-start+1
                p.with_suffix(".part").replace(p);return p
            except (AssertionError,requests.RequestException):
                if attempt==4:raise
                time.sleep(2**attempt)
    with ThreadPoolExecutor(16) as pool:segments=list(pool.map(fetch,range(0,total,chunk)))
    archive=stage/"reads.fastq.gz"
    digest=hashlib.md5()
    with archive.open("wb") as dest:
        for path in segments:
            with path.open("rb") as src:
                for block in iter(lambda:src.read(2<<20),b""):digest.update(block);dest.write(block)
    assert archive.stat().st_size==total and digest.hexdigest()==r.md5
    words=pd.read_table(root/"fetal_limb_rna_words.tsv",dtype={"acceptor":str})
    motifs={x.sequence.encode():(x.donor,x.acceptor,x.overhang) for x in words.itertuples()}
    cmd=["rg","--text","--fixed-strings","--file",str(cache/"words.txt"),"--before-context","1",
         "--no-context-separator","--no-line-number","--no-filename","--color","never","-"]
    with (stage/"matches.txt").open("wb") as fd,subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=fd) as rg:
        with gzip.open(archive,"rb") as source:shutil.copyfileobj(source,rg.stdin,1<<20)
        rg.stdin.close()
        assert rg.wait() in (0,1)
    lines=(stage/"matches.txt").read_bytes().splitlines();rows=[]
    for h,seq in zip(lines,lines[1:]):
        if not h.startswith(b"@") or not re.fullmatch(b"[ACGTN]+",seq):continue
        name=h.split()[0][1:].decode().split("/")[0]
        for d,a,k in {v for w,v in motifs.items() if w in seq}:rows.append([runid,mate,name,d,a,k])
    df=pd.DataFrame(rows,columns=["run","mate","read","donor","acceptor","overhang"]).drop_duplicates()
    out=cache/f"{runid}_{mate}.tsv.gz"
    tmp=stage/"verified.tsv.gz";df.to_csv(tmp,sep="\t",index=False);tmp.replace(out)
    print(runid,mate,total,digest.hexdigest(),len(df),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("run");p.add_argument("mate",type=int)
    args=p.parse_args();run(args.run,args.mate)
