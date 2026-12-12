"""Classify Dlk1 cDNA splice routes and terminal extent independently on each sequence."""
from pathlib import Path
import gzip,re,xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from fetal_clone_audit import ref,tag,edges,rc
HERE=Path(__file__).resolve().parent
LEFT=109459796;RIGHT=109460161
J={k:v for k,v in edges.items() if k!='common'}
START=109459606;END=109463750;K=18
# Keep words unique within the mm10 interval and require multiple collinear distal matches.
reference=ref(START,END)
index={}
for i in range(len(reference)-K+1):
    word=reference[i:i+K]
    index[word]=None if word in index else START+i

def inspect(seq):
    def hits(s):
        return [(i,g) for i in range(len(s)-K+1) if (g:=index.get(s[i:i+K])) is not None]
    forward=hits(seq);reverse=hits(rc(seq))
    if len(forward)==len(reverse):return None
    if len(reverse)>len(forward):seq=rc(seq);pairs=reverse
    else:pairs=forward
    if len(pairs)<6:return None
    left=seq.find(ref(LEFT,LEFT+20));right=seq.find(ref(RIGHT,RIGHT+20))
    size=right-left if 0<=left<right else -1
    routes={}
    for k in [8,12,18,24]:
        calls=[name for name,e in J.items() if tag(e,k) in seq]
        if ref(109459875,109459911) in seq and ref(109460090,109460135) in seq:calls.append('A')
        routes[k]=calls[0] if len(calls)==1 else ('unknown' if not calls else 'conflict')
    route=routes[12]
    span_ref=RIGHT-LEFT-(J[route][1]-J[route][0] if route in J else 0)
    # Anchor a diagonal at the last exact word in the sequenced locus. Require
    # another concordant word upstream to reject isolated short-word matches.
    candidates=[(i,g) for i,g in pairs if g>=RIGHT]
    if not candidates:return None
    end_i,end_g=candidates[-1]
    near=[(i,g) for i,g in candidates if i<=end_i and abs((end_i-i)-(end_g-g))<=20]
    if not any(end_g-g>=40 for i,g in near):return None
    tail=seq[end_i+K:]
    endpoint=end_g+K
    distal=any(g>=109462900 and g+K<=109463420 for i,g in near) and any(109460720<=g<109462900 for i,g in near)
    discrepancy=np.nan
    if route=='A':
        jr=seq.find(ref(109459875,109459911))
        discrepancy=(end_i+K-jr)-(endpoint-109459875)
    if route in J:
        jr=seq.find(tag(J[route],12))+12
        discrepancy=(end_i+K-jr)-(endpoint-J[route][1])
        if jr+12>end_i:distal=False
    return dict(route=route,route8=routes[8],route18=routes[18],route24=routes[24],outer_span=size,expected_span=span_ref,outer_agrees=size>=0 and abs(size-span_ref)<=2,upstream_spliced=tag(edges['common'],12) in seq,end0=endpoint,distal=distal,last_exact_word=end_g,route_to_end_indel=discrepancy,first_exact_genome=pairs[0][1],first_exact_query=pairs[0][0],unaligned=tail.decode(),tail_As=len(tail)-len(tail.lstrip(b'A')),next20=ref(endpoint,endpoint+20).decode())
def raw_files():
    merged=HERE/'fetal_postnatal_encode_reads.tsv.gz'
    return [merged] if merged.exists() else sorted((HERE.parent/'dlk1_neural_fastq').glob('*.tsv.gz'))

def main():
    out=[]
    for r in ET.parse(gzip.open(HERE/'fetal_postnatal_hagan.xml.gz')).getroot():
        acc=r.findtext('GBSeq_accession-version');s=inspect(r.findtext('GBSeq_sequence').upper().encode())
        assert s
        out.append(dict(read=acc,**s))
    h=pd.DataFrame(out);h.to_csv(HERE/'fetal_postnatal_hagan_routes.tsv',sep='\t',index=False)
    print(h[['read','route','outer_agrees','distal','end0','tail_As']].to_string(index=False))
    files=raw_files()
    records=[]
    for f in files:
        for r in pd.read_table(f).itertuples():
            s=inspect(r.sequence.upper().encode())
            if s:records.append(dict(file=r.file,read=r.read,**s))
    if records:
        z=pd.DataFrame(records)
        z.to_csv(HERE/'fetal_postnatal_encode_linkage.tsv.gz',sep='\t',index=False)
        print(z.groupby(['route','distal']).size())
if __name__=='__main__':main()
