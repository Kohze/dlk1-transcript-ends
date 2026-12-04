"""Read exact local splice and continuous words from primary human fetal adrenal alignments."""
import struct
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import pandas as pd
import requests
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from wgbs_fragments import RemoteBam
exps=["ENCSR688YOZ","ENCSR740OPV","ENCSR120NEA","ENCSR335GET"]
def api(url,params=None):
    r=requests.get(url,params=params,timeout=60);r.raise_for_status();return r.json()
base=100734300
dna=api("https://api.genome.ucsc.edu/getData/sequence",dict(genome="hg38",chrom="chr14",start=base,end=100734800))["dna"].upper()
def exact(a,b,k):return dna[a-base-k:a-base]+dna[b-base:b-base+k]
def one(exp):
    j=api(f"https://www.encodeproject.org/experiments/{exp}/",{"format":"json"})
    files=[f for f in j["files"] if f.get("assembly")=="GRCh38" and f["output_type"]=="alignments" and f["status"]=="released" and any("V29" in x["title"] for x in f.get("analyses",[]))]
    assert len(files)==1
    f=files[0];src=f["cloud_metadata"]["url"]
    bam=RemoteBam(src,f["file_size"])
    tid=next(i for i,(name,_) in enumerate(bam.refs) if name=="chr14")
    lower=(tid,100734148);upper=(tid,100734428)
    def bracket(bound):
        lo,hi=0,bam.size
        while hi-lo>262144:
            middle=(lo+hi)//2
            off,data=bam.blocks(middle,min(middle+131072,bam.size))
            _,coord=bam.first_record(data)
            if coord<bound:lo=off
            else:hi=off
        return lo,hi
    begin,_=bracket(lower);_,end=bracket(upper)
    off,data=bam.blocks(begin-131072,end+131072)
    p,first=bam.first_record(data);assert first<lower
    evidence=defaultdict(set)
    while (rec:=bam.record(data,p)) is not None:
        after,coord=rec
        if coord>upper:break
        row=data[p:after];p=after
        if coord<lower:continue
        _,_,pos,bmq,flags,n=struct.unpack_from("<iiiIIi",row)
        flag=flags>>16;mq=(bmq>>8)&255
        if flag&0xf04 or mq<30:continue
        ln=bmq&255;nc=flags&65535;name=row[36:36+ln-1].decode()
        ops=struct.unpack_from("<"+"I"*nc,row,36+ln)
        offset=36+ln+4*nc
        alphabet="=ACMGRSVTWYHKDBN";seq="".join(alphabet[v>>4]+alphabet[v&15] for v in row[offset:offset+(n+1)//2])[:n]
        qual=row[offset+(n+1)//2:offset+(n+1)//2+n]
        bounds=[];ref=pos;q=0
        for op in ops:
            length,code=op>>4,op&15
            bounds.append((ref,q,length,code))
            if code in [0,2,3,7,8]:ref+=length
            if code in [0,1,4,7,8]:q+=length
        for donor in (100734368,100734428):
            for i,(rpos,qpos,length,code) in enumerate(bounds):
                if code in [0,7,8] and rpos<donor<rpos+length:
                    a=donor;center=qpos+donor-rpos;extent=min(donor-rpos,rpos+length-donor)
                elif code==3 and rpos==donor and i and i+1<len(bounds) and bounds[i-1][3] in [0,7,8] and bounds[i+1][3] in [0,7,8]:
                    a=donor+length;center=qpos;extent=min(bounds[i-1][2],bounds[i+1][2])
                else:continue
                if a<base or a>=base+480:continue
                for k in (10,15):
                    if extent>=k and seq[center-k:center+k]==exact(donor,a,k) and min(qual[center-k:center+k])>=20:
                        evidence[donor,a,k].add(name)
    assert rec is not None and coord>upper
    rows=[]
    for donor in [100734368,100734428]:
        for a in [donor,100734578,100734581,100734647,100734653,100734731]:
            for k in [10,15]:
                rows.append(dict(experiment=exp,bam=f["accession"],sample=j["biosample_summary"],url=src,donor0=donor,acceptor0=a,anchor=k,fragments=len(evidence[donor,a,k])))
    return rows
with ThreadPoolExecutor(4) as pool:
    out=pd.DataFrame([r for batch in pool.map(one,exps) for r in batch])
out.to_csv(root/"fetal_dlk1_human_adrenal_fragments.tsv",sep="\t",index=False)
print(out.query("anchor==15").pivot(index="experiment",columns=["donor0","acceptor0"],values="fragments").to_string())
