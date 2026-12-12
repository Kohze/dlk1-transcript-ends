"""Read local haplotypes from intact DNMT3B target-spanning RNA fragments in equal-length FASTQ prefixes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import sys
import time
import zlib
import pandas as pd
import requests
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
def rev(s):return s.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1]
# Use exact flanks outside the two RNA coverage troughs, independently of the bases between them.
gaps={1:(153677554,153677577),2:(153661523,153661536)}
rules=[]
for target,(low,high) in gaps.items():
    left=reference_sequence("chr2",low-14,low).encode()
    right=reference_sequence("chr2",high,high+14).encode()
    reference=reference_sequence("chr2",low,high)
    for forward,a,b in [(True,left,right),(False,rev(right),rev(left))]:
        rules.append((target,forward,reference,re.compile(a+b"([ACGT]{0,60}?)"+b)))
find=re.compile(b"|".join(m.pattern for _,_,_,m in rules))
def scan(args):
    row,limit,cache=args
    stem=cache/f"{row.run}_{row.mate}_{limit}"
    out=stem.with_suffix(".tsv")
    qc=stem.with_suffix(".qc.tsv")
    if out.exists() and qc.exists():return
    rows=[]
    decoder=zlib.decompressobj(31)
    tail=b""
    nbytes=nreads=0
    with requests.get(row.url,headers={"Range":f"bytes=0-{limit-1}"},stream=True,timeout=(20,120)) as response:
        response.raise_for_status()
        assert response.status_code==206 and response.headers["Content-Range"].startswith(f"bytes 0-{limit-1}/")
        for block in response.iter_content(2**19):
            nbytes+=len(block)
            lines=(tail+decoder.decompress(block)).split(b"\n")
            n=(len(lines)-1)//4
            tail=b"\n".join(lines[4*n:])
            if not n:continue
            assert lines[0].startswith(b"@") and lines[4*n-2].startswith(b"+")
            nreads+=n
            for i,seq in enumerate(lines[1:n*4:4]):
                if not find.search(seq):continue
                for target,forward,ref,pattern in rules:
                    m=pattern.search(seq)
                    if m:
                        v=m[1] if forward else rev(m[1])
                        quality=lines[4*i+3][m.start():m.end()]
                        rows.append(dict(run=row.run,mate=row.mate,read=lines[4*i].split()[0][1:].split(b"/")[0].decode(),
                                         target=target,ref=ref,allele=v.decode(),min_q=min(quality)-33))
    assert nbytes==limit
    pd.DataFrame(rows,columns=["run","mate","read","target","ref","allele","min_q"]).to_csv(out,sep="\t",index=False)
    pd.DataFrame([dict(run=row.run,mate=row.mate,bytes_scanned=nbytes,complete_reads=nreads)]).to_csv(qc,sep="\t",index=False)
    print(row.run,row.mate,nreads,len(rows),flush=True)
def scan_with_retry(task):
    for attempt in range(5):
        try:return scan(task)
        except requests.RequestException:
            if attempt==4:raise
            time.sleep(2**attempt)
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--mib",type=int,default=128)
    opts=parser.parse_args()
    meta=pd.read_table(root/"fetal_limb_rna_sources.tsv")
    meta=meta[(meta.genotype=="deltaDNMT3B")|meta.rep.isin([3,4])]
    cache=root/"ringel_target_scan"
    cache.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(scan_with_retry,[(r,opts.mib*2**20,cache) for r in meta.itertuples()]))
    limit=opts.mib*2**20
    stems=[cache/f"{r.run}_{r.mate}_{limit}" for r in meta.itertuples()]
    q=pd.concat(pd.read_table(s.with_suffix(".qc.tsv")) for s in stems)
    q.merge(meta[["run","mate","gsm","genotype"]],validate="one_to_one").to_csv(root/"fetal_limb_dnmt3b_haplotype_sampling.tsv",sep="\t",index=False)
    hits=pd.concat(pd.read_table(s.with_suffix(".tsv"),keep_default_na=False) for s in stems)
    measurements=[]
    for min_q in [0,20,30]:
        selected=hits[hits.min_q>=min_q].drop_duplicates(["run","read","target","allele"])
        selected=selected[~selected.duplicated(["run","read","target"],keep=False)]
        counts=selected.groupby(["run","target","ref","allele"]).size().rename("fragments").reset_index()
        measurements.append(counts.assign(min_q=min_q))
    m=pd.concat(measurements).merge(meta[["run","gsm","genotype"]].drop_duplicates(),on="run",validate="many_to_one")
    m.to_csv(root/"fetal_limb_dnmt3b_haplotype_counts.tsv",sep="\t",index=False)
    print(m.query("min_q==20").to_string(index=False))

