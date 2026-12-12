"""Retrieve only Dlk1 alignments from eight archived fetal genomic BAMs."""
from pathlib import Path
import pandas as pd
import hashlib, struct, sys
from concurrent.futures import ThreadPoolExecutor
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from wgbs_fragments import RemoteBam

def one(s):
    file=HERE/(s.bam+'_fragments.tsv.gz')
    if file.exists():return
    remote=RemoteBam(s.url,s.size)
    try: blob=remote.slice('chr12',109452800,109463340)
    finally:remote.session.close()
    i=len(remote.header);rows=[]
    while i<len(blob):
        size=struct.unpack_from('<i',blob,i)[0]
        record=blob[i+4:i+4+size];i+=size+4
        chrom,start,bmn,fn,seq_len=struct.unpack_from('<iiIIi',record)
        nl=bmn & 255;mq=(bmn>>8)&255;flag=fn>>16;nc=fn&65535
        if flag&0xf05 or mq<30 or seq_len!=100:continue
        name=record[32:32+nl-1]
        cigar=struct.unpack_from('<'+'I'*nc,record,32+nl)
        # Uniform-position likelihood is defined for full-length, gap-free alignments within exon blocks.
        if any((v&15) not in [0,3,7,8] for v in cigar):continue
        pos=start;left=pos;blocks=[]
        for v in cigar:
            n,op=v>>4,v&15
            if op==3:blocks.append((left,pos));left=pos+n
            pos+=n
        blocks.append((left,pos))
        if left>=109463336 or start<109452822:continue
        key=hashlib.sha256(name).hexdigest()
        rows.append((key,','.join(f'{a}-{b}' for a,b in blocks)))
    d=pd.DataFrame(rows,columns=['fragment','blocks']).drop_duplicates()
    d=d[~d.fragment.duplicated(keep=False)].copy();assert d.fragment.is_unique
    d.to_csv(file,sep='\t',index=False)
    print(s.bam,len(d),flush=True)
if __name__=='__main__':
    data=pd.read_table((HERE if HERE.name=='source_data' else HERE.parent)/'dlk1_bam_sources.tsv')
    with ThreadPoolExecutor(5) as pool:list(pool.map(one,data.itertuples()))
