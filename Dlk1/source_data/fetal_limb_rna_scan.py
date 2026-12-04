"""Count Dlk1 junction sequences in complete ENA forelimb FASTQs, retaining mate identity."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import hashlib
import io
import os
import re
import subprocess
import zlib
import sys
import pandas as pd
import requests

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
series="GSE185766"
cache=root/"ringel_fastq_scan"
cache.mkdir(exist_ok=True)
manifest=root/"fetal_limb_rna_sources.tsv"
if not manifest.exists():
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/{series}/soft/{series}_family.soft.gz"
    response=requests.get(url,timeout=50)
    response.raise_for_status()
    rows=[]
    for b in gzip.decompress(response.content).decode().split("^SAMPLE = ")[1:]:
        title=re.search(r"!Sample_title = (.+)",b)[1].strip()
        match=re.fullmatch(r"RNA-seq__limb_E115_(wt|deltaDNMT3B)_mouse_Rep-(\d+)",title)
        if not match:continue
        srx=re.search(r"!Sample_relation = SRA: .*?(SRX\d+)",b)[1]
        r=requests.get("https://www.ebi.ac.uk/ena/portal/api/filereport",params=dict(accession=srx,result="read_run",fields="run_accession,library_layout,fastq_ftp,fastq_bytes,fastq_md5"),timeout=50)
        r.raise_for_status()
        for rec in pd.read_table(io.StringIO(r.text)).itertuples():
            for i,(path,size,md5) in enumerate(zip(rec.fastq_ftp.split(";"),str(rec.fastq_bytes).split(";"),rec.fastq_md5.split(";")),1):
                rows.append(dict(gsm=b.splitlines()[0],genotype=match[1],rep=int(match[2]),experiment=srx,run=rec.run_accession,mate=i,url="https://"+path,size=int(size),md5=md5))
    meta=pd.DataFrame(rows)
    assert meta.gsm.nunique()==8 and not meta.duplicated(["run","mate"]).any()
    meta.to_csv(manifest,sep="\t",index=False)
meta=pd.read_table(manifest)
probe=root/"fetal_limb_rna_words.tsv"
if probe.exists():
    motifs={r.sequence.encode():(r.donor,r.acceptor,r.overhang)
            for r in pd.read_table(probe,dtype={"acceptor":str}).itertuples()}
else:
    from p39_responder_branches import reference_sequence
    motifs={}
    for donor,start in [("D",109459833),("C",109459893)]:
        for label,end in [("042",109460042),("045",109460045),("111",109460111),("117",109460117)]:
            for k in [12,15]:
                word=(reference_sequence("chr12",start-1-k,start-1)+reference_sequence("chr12",end,end+k)).encode()
                for w in [word,word.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1]]:
                    assert w not in motifs
                    motifs[w]=(donor,label,k)
    pd.DataFrame([(w.decode(),*v) for w,v in motifs.items()],columns=["sequence","donor","acceptor","overhang"]).to_csv(probe,sep="\t",index=False)
pattern=cache/"words.txt"
pattern.write_bytes(b"\n".join(w for w,v in motifs.items() if v[2]==12)+b"\n")
def linux(path):
    path=path.resolve()
    return "/mnt/"+path.drive[0].lower()+path.as_posix()[2:]
def scan(s):
    out=cache/f"{s.run}_{s.mate}.tsv.gz"
    if out.exists():return pd.read_table(out,dtype={"acceptor":str})
    # Stream one verified gzip file through grep. Read identifiers and candidate sequences alone are retained.
    cmd=["rg","--text","--fixed-strings","--file",str(pattern),"--before-context","1",
         "--no-context-separator","--no-line-number","--no-filename","--color","never","-"]
    for attempt in range(3):
        try:
            digest=hashlib.md5()
            size=0
            decoder=zlib.decompressobj(31)
            with (cache/f"{s.run}_{s.mate}.hits").open("wb") as target,subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=target) as process:
                try:
                    with requests.get(s.url,stream=True,timeout=(20,150)) as response:
                        response.raise_for_status()
                        for block in response.iter_content(2**20):
                            digest.update(block)
                            size+=len(block)
                            process.stdin.write(decoder.decompress(block))
                        process.stdin.write(decoder.flush())
                        assert decoder.eof and not decoder.unused_data
                finally:process.stdin.close()
                if process.wait() not in (0,1):raise ValueError("Incomplete gzip stream")
            assert size==s.size and digest.hexdigest()==s.md5
            break
        except (requests.RequestException,zlib.error,ValueError,AssertionError,BrokenPipeError):
            if attempt==2:
                from fetal_limb_rna_range_recovery import run
                run(s.run,s.mate)
                return pd.read_table(out,dtype={"acceptor":str})
    lines=(cache/f"{s.run}_{s.mate}.hits").read_bytes().splitlines()
    rows=[]
    for h,seq in zip(lines,lines[1:]):
        if not h.startswith(b"@") or not re.fullmatch(b"[ACGTN]+",seq):continue
        read=h.split()[0][1:].decode().split("/")[0]
        for (donor,acceptor,k) in {v for w,v in motifs.items() if w in seq}:
            rows.append([s.run,s.mate,read,donor,acceptor,k])
    hits=pd.DataFrame(rows,columns=["run","mate","read","donor","acceptor","overhang"]).drop_duplicates()
    tmp=out.with_suffix(".part")
    hits.to_csv(tmp,sep="\t",index=False,compression="gzip")
    tmp.replace(out)
    print(s.run,s.mate,size,len(hits),flush=True)
    return hits
with ThreadPoolExecutor(16) as pool:
    hits=pd.concat(pool.map(scan,meta.itertuples()),ignore_index=True)
hits.to_csv(root/"fetal_limb_rna_hits.tsv.gz",sep="\t",index=False)
