"""Inspect native DNA alleles in bisulfite-converted read prefixes at two published Dnmt3b target intervals."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import io
import re
import subprocess
import time
import zlib
import pandas as pd
import requests
from fetal_limb_dnmt3b_target_haplotypes import gaps,reference_sequence,rev

root=Path(__file__).resolve().parent
cache=root/"ringel_target_dna"
cache.mkdir(exist_ok=True)
manifest=root/"fetal_limb_dnmt3b_target_dna_sources.tsv"
def sources():
    if manifest.exists():return pd.read_table(manifest)
    u="https://www.ebi.ac.uk/ena/portal/api/filereport"
    result=requests.get(u,params=dict(accession="SRP341070",result="read_run",fields="run_accession,experiment_accession,fastq_ftp,fastq_bytes,fastq_md5"),timeout=45)
    result.raise_for_status()
    runs=pd.read_table(io.StringIO(result.text))
    profiles=pd.read_table(root/"fetal_limb_dnmt3b_reprocessed.tsv").drop_duplicates("gsm")
    meta=profiles.merge(runs,left_on="srx",right_on="experiment_accession",validate="one_to_one")
    assert len(meta)==4
    meta["filename_group"]=meta.url.str.contains("3BKO").map({True:"KO",False:"WT"})
    meta["fastq"]=meta.fastq_ftp.str.split(";").str[0].radd("https://")
    meta["size"]=meta.fastq_bytes.str.split(";").str[0].astype("int64")
    cols=["gsm","srx","run_accession","filename_group","fastq","size"]
    meta[cols].to_csv(manifest,sep="\t",index=False)
    return meta[cols]

def converted(seq,chem):
    return seq.replace(b"C",b"[CT]") if chem=="CT" else seq.replace(b"G",b"[GA]")

def patterns():
    rules=[]
    for target,(a,b) in gaps.items():
        left=reference_sequence("chr2",a-19,a).encode()
        right=reference_sequence("chr2",b,b+19).encode()
        for direction,x,y in [("+",left,right),("-",rev(right),rev(left))]:
            for chemistry in ["CT","GA"]:
                pat=converted(x,chemistry)+b"([ACGT]{0,60})"+converted(y,chemistry)
                genomic_chem=chemistry if direction=="+" else ("GA" if chemistry=="CT" else "CT")
                rules.append((target,direction,genomic_chem,pat))
    return rules

def fetch(row,target_size):
    dest=cache/(row.run_accession+"_1.prefix")
    written=dest.stat().st_size if dest.exists() else 0
    with requests.Session() as session,dest.open("ab") as file:
        while written<target_size:
            end=min(written+(16<<20),target_size)-1
            for attempt in range(5):
                try:
                    with session.get(row.fastq,headers={"Range":f"bytes={written}-{end}"},timeout=(12,120)) as response:
                        response.raise_for_status()
                        if response.status_code!=206 or response.headers.get("Content-Range")!=f"bytes {written}-{end}/{row.size}":
                            raise OSError("Archive returned an inconsistent byte range")
                        block=response.content
                        if len(block)!=end-written+1:raise OSError("Truncated byte range")
                    break
                except (requests.RequestException,OSError):
                    if attempt==4:raise
                    time.sleep(2**attempt)
            file.write(block);file.flush()
            written+=len(block)
    return dest

def scan(row,target_size,pfile,rules,cached_only=False):
    out=cache/f"{row.run_accession}_{target_size}_dna.tsv"
    if out.exists():return pd.read_table(out,keep_default_na=False)
    src=cache/(row.run_accession+"_1.prefix")
    if cached_only:
        if not src.exists() or src.stat().st_size<target_size:
            raise OSError("Complete requested prefix is not yet available")
    else:
        src=fetch(row,target_size)
    # This is intentionally a bounded prefix. Emit only complete four-line FASTQ records.
    rawhits=cache/f"{row.run_accession}_{target_size}_candidate.txt"
    cmd=["rg","--text","--file",str(pfile),"--no-context-separator","--no-line-number","--no-filename","--color","never","-B1","-A2","-"]
    dec=zlib.decompressobj(31)
    tail=b""
    nreads=0
    with src.open("rb") as f,rawhits.open("wb") as fd,subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=fd) as rg:
        nbytes=0
        while nbytes<target_size:
            block=f.read(min(1<<20,target_size-nbytes))
            assert block
            nbytes+=len(block)
            lines=(tail+dec.decompress(block)).split(b"\n")
            n=(len(lines)-1)//4
            if n:
                assert lines[0].startswith(b"@") and lines[4*n-2].startswith(b"+")
                rg.stdin.write(b"\n".join(lines[:4*n])+b"\n")
                nreads+=n
            tail=b"\n".join(lines[4*n:])
        rg.stdin.close()
        if rg.wait() not in (0,1):raise OSError("DNA scan failed")
    lines=rawhits.read_bytes().splitlines()
    rows=[]
    for i,header in enumerate(lines[:-3]):
        seq,plus,qual=lines[i+1:i+4]
        if not (header.startswith(b"@") and plus.startswith(b"+") and len(qual)==len(seq)):continue
        for target,direction,chem,p in rules:
            m=re.search(p,seq)
            if m:
                allele=m[1] if direction=="+" else rev(m[1])
                rows.append(dict(gsm=row.gsm,run=row.run_accession,read=header.split()[0][1:].decode(),
                                 target=target,direction=direction,genomic_conversion=chem,observed=allele.decode(),
                                 min_q=min(qual[m.start():m.end()])-33))
    hits=pd.DataFrame(rows,columns=["gsm","run","read","target","direction","genomic_conversion","observed","min_q"])
    pd.DataFrame([dict(gsm=row.gsm,run=row.run_accession,compressed_bytes=target_size,complete_reads=nreads)]).to_csv(out.with_suffix(".qc.tsv"),sep="\t",index=False)
    tmp=out.with_suffix(".tmp");hits.to_csv(tmp,sep="\t",index=False);tmp.replace(out)
    print(row.gsm,nreads,len(rows),flush=True)
    return hits

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mib",type=int,default=4096)
    p.add_argument("--cached-only",action="store_true")
    args=p.parse_args()
    meta=sources()
    rules=patterns()
    pfile=cache/"paired_flanks.regex";pfile.write_bytes(b"\n".join(rule[-1] for rule in rules)+b"\n")
    with ThreadPoolExecutor(4) as pool:
        results=pd.concat(pool.map(lambda row:scan(row,args.mib<<20,pfile,rules,args.cached_only),meta.itertuples()))
    dest=cache/f"snapshot_{args.mib}MiB.tsv" if args.cached_only else root/"fetal_limb_dnmt3b_target_dna_hits.tsv"
    results.to_csv(dest,sep="\t",index=False)

