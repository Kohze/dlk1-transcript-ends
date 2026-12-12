"""Classify raw 150-base embryo reads carrying a 20-base-per-side apparent Ubb junction."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import io
import re
import sys
import zlib
import gzip
import ahocorasick
import pandas as pd
import requests
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
from sorted_cortex_splicing import BASE
study="SRP201807"
metadata=pd.read_table(BASE+f"/metadata/07/{study}/sra.sra.{study}.MD.gz",compression="gzip")
# Use the first archived technical run of each of the three WT embryos.
samples=metadata[metadata.sample_title.isin(["RNA-seq WT 1","RNA-seq WT 2","RNA-seq WT 3"])].sort_values("external_id").drop_duplicates("sample_acc")
assert len(samples)==3
res=requests.get("https://www.ebi.ac.uk/ena/portal/api/filereport",params=dict(accession=study,result="read_run",fields="run_accession,fastq_ftp,fastq_bytes,read_count,base_count"),timeout=45)
res.raise_for_status()
samples=samples.merge(pd.read_table(io.StringIO(res.text)),left_on="external_id",right_on="run_accession",validate="one_to_one")
assert (samples.base_count==300*samples.read_count).all()
def rev(b):return b.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1]
probes=[]
for donor,acc in [(62552597,62552824),(62552650,62552877)]:
    left=reference_sequence("chr11",donor-151,donor-1).encode()
    right=reference_sequence("chr11",acc,acc+150).encode()
    probes.append((donor,left[-20:]+right[:20],left+right))
store=root/"ubb_raw_donor_cache_v2"
store.mkdir(exist_ok=True)
def fetch(r):
    path=store/f"{r.external_id}_mate1.tsv"
    if path.exists():return pd.read_table(path)
    size=32<<20
    u="https://"+r.fastq_ftp.split(";")[0]
    resp=requests.get(u,headers={"Range":f"bytes=0-{size-1}"},timeout=120)
    resp.raise_for_status()
    assert resp.status_code==206 and len(resp.content)==size and resp.headers["Content-Range"].startswith(f"bytes 0-{size-1}/")
    lines=zlib.decompressobj(31).decompress(resp.content).split(b"\n")
    n=(len(lines)-1)//4
    rows=[]
    for i in range(n):
        seq=lines[4*i+1]
        for donor,word,model in probes:
            for w,reverse in [(word,False),(rev(word),True)]:
                if w not in seq:continue
                q=rev(seq) if reverse else seq
                qual=lines[4*i+3][::-1] if reverse else lines[4*i+3]
                sites=[m.start() for m in re.finditer(b"(?="+word+b")",q)]
                compatible=[k for k in sites if model[130-k:130-k+len(q)]==q]
                positions=compatible or sites
                rows.append(dict(sample=r.sample_acc,run=r.external_id,read=lines[4*i].split()[0][1:].decode(),
                                 donor=donor,sequence=q.decode(),junction_q=max(min(qual[k:k+40])-33 for k in positions),
                                 min_q=min(qual)-33,split_exact=bool(compatible)))
    df=pd.DataFrame(rows)
    df.to_csv(path,sep="\t",index=False)
    pd.DataFrame([dict(run=r.external_id,url=u,bytes=size,reads=n)]).to_csv(store/f"{r.external_id}_qc.tsv",sep="\t",index=False)
    return df
with ThreadPoolExecutor(3) as ex:raw=pd.concat(ex.map(fetch,samples.itertuples()))
# A reference match anywhere on either strand is sufficient to make a local splice interpretation ambiguous.
a=ahocorasick.Automaton()
seqs=defaultdict(set)
for q in raw.sequence.unique():
    for s in (q,rev(q.encode()).decode()):seqs[s].add(q)
for w in seqs:a.add_word(w,w)
a.make_automaton()
hits=defaultdict(set)
ref=root.parent/"heart_reference"
for mode,path,opener in [("genome",ref/"genome.fa",open),("rna",ref/"gencode.vM21.transcripts.fa.gz",gzip.open)]:
    with opener(path,"rt",encoding="ascii") as f:
        name="";offset=0;tail="";parts=[];size=0
        def flush():
            global offset,tail,parts,size
            seq=tail+"".join(parts).upper()
            for end,word in a.iter(seq):
                if end<len(tail):continue
                label=f"{name}:{offset-len(tail)+end-len(word)+1}" if mode=="genome" else name.split("|")[5]
                for q in seqs[word]:hits[q,mode].add(label)
            offset+=size;tail=seq[-149:];parts=[];size=0
        for line in f:
            if line.startswith(">"):flush();name=line[1:].split()[0];offset=0;tail=""
            else:
                piece=line.strip();size+=len(piece);parts.append(piece)
                if size>=2**20:flush()
        flush()
raw["contiguous"]=raw.sequence.map(lambda s:len(hits[s,"genome"]))
raw["rna_genes"]=raw.sequence.map(lambda s:",".join(sorted(hits[s,"rna"])))
raw.to_csv(root/"fetal_embryo_ubb_raw_specificity.tsv.gz",sep="\t",index=False)
qc=pd.concat(pd.read_table(p) for p in store.glob("*_qc.tsv"))
qc.to_csv(root/"fetal_embryo_ubb_raw_sources.tsv",sep="\t",index=False)
print(raw.assign(genome=raw.contiguous>0).query("junction_q>=20").groupby(["donor","split_exact","genome"]).size())
