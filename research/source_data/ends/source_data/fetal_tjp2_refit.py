"""Fit the same single-read splice blocks to native and expanded Tjp2 catalogues."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import re
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd
import requests
from fetal_end_models import compatible, fit

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))

def extract(lib):
    from wgbs_fragments import RemoteBam
    r=requests.head(lib.url,timeout=30)
    r.raise_for_status()
    remote=RemoteBam(lib.url,int(r.headers["Content-Length"]))
    try:blob=remote.slice("chr19",24093000,24227000)
    finally:remote.session.close()
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/"locus.bam"
        p.write_bytes(blob)
        path="/mnt/"+p.drive[0].lower()+p.as_posix()[2:]
        sam=subprocess.check_output(["wsl","-d","Ubuntu","--","samtools","view",path],encoding="utf8")
    rows=[]
    for line in sam.splitlines():
        name,flag,ch,pos,qual,cigar,*_=line.split("\t")
        flag=int(flag)
        if ch!="chr19" or flag&0xf04 or int(qual)<30 or (flag&1 and (not flag&2 or not flag&64)):continue
        if not re.fullmatch(r"\d+M(?:\d+N\d+M)*",cigar):continue
        start=int(pos)-1
        blocks=[]
        for n,op in re.findall(r"(\d+)([MN])",cigar):
            if op=="M":blocks.append((start,start+int(n)))
            start+=int(n)
        length=sum(b-a for a,b in blocks)
        rows.append([lib.bam,hashlib.sha256(name.encode()).hexdigest()[:20],length,",".join(f"{a}-{b}" for a,b in blocks)])
    return rows

path=root/"fetal_tjp2_refit_reads.tsv.gz"
if not path.exists():
    libs=pd.read_table(root/"fetal_tjp2_bam.tsv").drop_duplicates("bam")
    with ThreadPoolExecutor(2) as pool:
        rows=[r for g in pool.map(extract,libs.itertuples()) for r in g]
    pd.DataFrame(rows,columns=["bam","fragment","length","blocks"]).to_csv(path,sep="\t",index=False)
reads=pd.read_table(path)
assert not reads.duplicated(["bam","fragment"]).any()
def catalogue(track):
    models=json.loads((root/f"fetal_tjp2_{track}.json").read_bytes())[track]
    return {tx["name"]:tuple(zip(map(int,tx["exonStarts"].strip(",").split(",")),map(int,tx["exonEnds"].strip(",").split(","))))
            for tx in models if tx["name2"]=="Tjp2"}
base=catalogue("wgEncodeGencodeCompVM21")
ref=catalogue("ncbiRefSeq")
target=base["ENSMUST00000232956.1"]
swap=tuple((a,24095590 if b==24095584 else b) for a,b in target)
assert swap!=target and swap not in base.values()
known=["NM_001376368.1","NM_001360392.1"]
variants={"M21":[],"six-base change":[swap],"two RefSeq":[ref[k] for k in known],
          "other RefSeq":[v for k,v in ref.items() if k not in known],"all RefSeq":list(ref.values())}
records=[]
sensitivity=[]
for bam,g in reads.groupby("bam"):
    length=int(g.length.mode().iloc[0])
    g=g.loc[g.length==length].copy()
    g["fold"]=[int(v[:8],16)%5 for v in g.fragment]
    tab=g.groupby(["blocks","fold"]).size().unstack(fill_value=0)
    blocks=[tuple(tuple(map(int,v.split("-"))) for v in s.split(",")) for s in tab.index]
    def junctions(seq,min_flank):
        return {(b,c) for (a,b),(c,d) in zip(seq,seq[1:]) if min(b-a,d-c)>=min_flank}
    terminal=[(24095584,24096583),(24095590,24096583)]
    obs=np.array([[edge in junctions(s,8) for edge in terminal] for s in blocks])
    for label,extras in variants.items():
        models=list(dict.fromkeys([*base.values(),*extras]))
        assign=np.array([[edge in junctions(s,0) for edge in terminal] for s in models])
        masks=np.array([[compatible(s,m) for m in models] for s in blocks])
        mask,ix=np.unique(masks,axis=0,return_inverse=True)
        eff=np.array([sum(b-a for a,b in s)-length+1 for s in models])
        if label in ["M21","six-base change","two RefSeq"]:
            terminal_evidence=np.array([bool(set(terminal)&junctions(s,0)) for s in blocks])
            train=np.bincount(ix,weights=tab.sum(axis=1)*(~terminal_evidence),minlength=len(mask))
            for tilt in [.1,1,10]:
                weight=fit(mask,train,eff,initial=np.where(assign[:,1],tilt,1.))
                lo,hi=weight@assign
                sensitivity.append([bam,label,tilt,hi/(lo+hi)])
        for fold in range(5):
            train=np.bincount(ix,weights=tab.sum(axis=1)-tab[fold],minlength=len(mask))
            weight=fit(mask,train,eff)
            lo,hi=weight@assign
            test=tab[fold].to_numpy()@obs
            records.append([bam,length,label,fold,len(models),int(tab.sum(axis=1)[masks.any(axis=1)].sum()),*test,hi/(lo+hi)])
t=pd.DataFrame(records,columns="bam length catalogue fold models compatible test_low test_high predicted_high".split())
t.to_csv(root/"fetal_tjp2_refit_folds.tsv",sep="\t",index=False)
pd.DataFrame(sensitivity,columns=["bam","catalogue","initial_high_multiplier","masked_high"]).to_csv(root/"fetal_tjp2_refit_masked.tsv",sep="\t",index=False)
print(t.groupby(["bam","catalogue"]).agg({"length":"first","compatible":"first","test_low":"sum","test_high":"sum","predicted_high":"mean"}).round(3).to_string())
