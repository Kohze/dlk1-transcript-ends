"""Prepare the identical eight archived read subsets and nested locus transcript references."""
from pathlib import Path
import gzip, hashlib, struct,sys
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
p=Path(__file__).resolve().parent
src=p.parent
work=src.parent if (src.parent/'dlk1_bam_sources.tsv').exists() else src
sys.path.insert(0,str(work))
from wgbs_fragments import RemoteBam
def extract(s):
    targets=set(pd.read_table(src/f"{s.bam}_fragments.tsv.gz").fragment)
    bam=RemoteBam(s.url,s.size)
    try: raw=bam.slice('chr12',109452800,109463340)
    finally:bam.session.close()
    i=len(bam.header);reads={}
    while i<len(raw):
        n=struct.unpack_from('<i',raw,i)[0];r=raw[i+4:i+4+n];i+=4+n
        _,_,bn,fn,l=struct.unpack_from('<iiIIi',r);name_len=bn&255;flag=fn>>16
        if flag&0xf05 or (bn>>8)&255<30 or l!=100:continue
        key=hashlib.sha256(r[32:32+name_len-1]).hexdigest()
        if key not in targets:continue
        off=32+name_len+4*(fn&65535)
        seq=''.join('=ACMGRSVTWYHKDBN'[(r[off+j//2]>>(4 if j%2==0 else 0))&15] for j in range(l))
        qual=''.join(chr(33+v) for v in r[off+(l+1)//2:off+(l+1)//2+l])
        if flag&16:seq=seq.translate(str.maketrans('ACGT','TGCA'))[::-1];qual=qual[::-1]
        assert key not in reads or reads[key]==(seq,qual)
        reads[key]=(seq,qual)
    assert reads.keys()==targets
    with gzip.open(p/(s.bam+'.fq.gz'),'wt',newline='\n') as f:
        for key,(seq,q) in sorted(reads.items()):f.write(f'@{key}\n{seq}\n+\n{q}\n')
    print(s.bam,len(reads),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool:list(pool.map(extract,pd.read_table(work/'dlk1_bam_sources.tsv').itertuples()))
