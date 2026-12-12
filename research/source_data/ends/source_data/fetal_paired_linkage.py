"""Link C/C2 junction reads to their own downstream mate on proper primary alignments."""
from pathlib import Path
from collections import defaultdict
import gzip,hashlib,struct
import pandas as pd

HERE=Path(__file__).resolve().parent
ACCEPTORS={109460111:('C','CAGCACACCCAGGGACAGGCCATC'),109460117:('C2','CAGCACACCCAGGCCATCTGCTTC')}
BASES='=ACMGRSVTWYHKDBN'
TERMINAL=(HERE/'fetal_paired_mm10_terminal.txt').read_text().strip()
def records(path, chrom_name='chr12', region_start=109460111, region_end=109463336, reference=TERMINAL):
    data=gzip.decompress(path.read_bytes())
    assert data[:4]==b'BAM\x01'
    pos=8+struct.unpack_from('<i',data,4)[0]
    n,=struct.unpack_from('<i',data,pos);pos+=4
    refs=[]
    for _ in range(n):
        size,=struct.unpack_from('<i',data,pos)
        refs.append(data[pos+4:pos+3+size].decode());pos+=8+size
    while pos<len(data):
        size,=struct.unpack_from('<i',data,pos)
        rec=data[pos+4:pos+4+size];pos+=size+4
        chrom,start,bmn,fn,length,mchrom,mstart,_=struct.unpack_from('<iiIIiiii',rec)
        flag=fn>>16
        if flag&0xf0c or flag&3!=3 or chrom!=mchrom or refs[chrom]!=chrom_name or (bmn>>8)&255<30:continue
        nl=bmn&255;nc=fn&65535
        cigar=struct.unpack_from('<'+'I'*nc,rec,32+nl)
        if any(c%16 not in (0,3,7,8) for c in cigar):continue
        seqoff=32+nl+4*nc;qoff=seqoff+(length+1)//2
        g=start;q=0;route=None
        for j,c in enumerate(cigar):
            span,op=divmod(c,16)
            if op==3:
                acceptor=g+span
                if chrom_name=='chr12' and g==109459892 and acceptor in ACCEPTORS and 0<j<len(cigar)-1 and min(cigar[j-1]>>4,cigar[j+1]>>4)>=12:
                    label,word=ACCEPTORS[acceptor]
                    actual=''.join(BASES[(rec[seqoff+i//2]>>(4 if i%2==0 else 0))&15] for i in range(q-12,q+12))
                    if actual==word and min(rec[qoff+q-12:qoff+q+12])>=20:route=label
            else:q+=span
            g+=span
        assert q==length
        terminal=len(cigar)==1 and region_start<=start and g<=region_end and length>=12
        if terminal:
            suffix=''.join(BASES[(rec[seqoff+i//2]>>(4 if i%2==0 else 0))&15] for i in range(length-12,length))
            terminal=(suffix==reference[g-region_start-12:g-region_start] and min(rec[qoff+length-12:qoff+length])>=20)
        yield rec[32:32+nl-1],(flag,start,mstart,g,terminal,route)

def main():
    rows=[];summary=[]
    for lib in pd.read_table(HERE/'fetal_paired_manifest.tsv').itertuples():
        groups=defaultdict(list)
        for k,r in records(HERE/'fetal_paired_slices'/(lib.bam+'.bam.gz')):groups[k].append(r)
        for name,pair in groups.items():
            if len(pair)!=2:continue
            u,v=pair
            if (u[0]^v[0])&0xf0!=0xf0 or (u[1],u[2])!=(v[2],v[1]):continue
            hits={r[5] for r in pair if r[5]}
            if len(hits)!=1:continue
            route=hits.pop()
            ends=[r[3] for r in pair if r[4] and 109460111<=r[1] and r[3]<=109463336]
            rows.append(dict(bam=lib.bam,fragment=hashlib.sha256(name).hexdigest(),route=route,junction_start=next(r[1] for r in pair if r[5]),end=max(ends,default=0)))
        for route in ['C','C2']:
            v=[x['end'] for x in rows if x['bam']==lib.bam and x['route']==route]
            summary.append(dict(bam=lib.bam,tissue=lib.tissue,age=lib.age,replicate=lib.replicate,route=route,verified_pairs=len(v),terminal_mate=sum(x>0 for x in v),past381=sum(x>=109460381+12 for x in v),past622=sum(x>=109460622+12 for x in v),distinct_past381=len({(x['junction_start'],x['end']) for x in rows if x['bam']==lib.bam and x['route']==route and x['end']>=109460393}),furthest=max(v,default=0)))
    pd.DataFrame(rows).to_csv(HERE/'fetal_paired_fragments.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    out=pd.DataFrame(summary)
    out.to_csv(HERE/'fetal_paired_support.tsv',sep='\t',index=False)
    print(out.to_string(index=False))
if __name__=='__main__':main()
