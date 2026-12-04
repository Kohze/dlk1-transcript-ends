"""Audit archival cDNA and all deposited cortical reads against mm10 Dlk1."""
from pathlib import Path
import gzip, json, re
from xml.etree import ElementTree as ET
from collections import Counter
import pandas as pd
P=Path(__file__).resolve().parent
seq=(P/'fetal_clone_reference.fa').read_text().splitlines()[1].encode()
def ref(a,b):return seq[a-109452800:b-109452800]
edges=dict(B=(109459892,109460045),B150=(109459892,109460042),C=(109459892,109460111),C2=(109459892,109460117),D=(109459832,109460111),D2=(109459832,109460117),common=(109458215,109459606))
def tag(edge,k):
    a,b=edge
    return ref(a-k,a)+ref(b,b+k)
def rc(s):return s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
def write(rows,name):pd.DataFrame(rows).to_csv(P/('fetal_clone_'+name+'.tsv'),sep='\t',index=False)
def clones():
    records={s.findtext('GBSeq_locus'):s for s in ET.parse(gzip.open(P/'fetal_clone_records.xml.gz')).getroot()}
    rows=[]
    for track in ('all_est','all_mrna'):
        for r in json.loads((P/f'fetal_clone_{track}.json').read_text()):
            starts=list(map(int,r['tStarts'].strip(',').split(',')))
            sizes=list(map(int,r['blockSizes'].strip(',').split(',')))
            js=set(zip([a+b for a,b in zip(starts,sizes)],starts[1:]))
            for route in ['C','C2']:
                if edges[route] not in js or r['strand']!='+':continue
                s=records[r['qName']]; read=s.findtext('GBSeq_sequence').upper().encode()
                quals={q.findtext('GBQualifier_name'):q.findtext('GBQualifier_value') for q in s.findall('.//GBQualifier')}
                tail=read[r['qEnd']:].decode()
                rows.append(dict(accession=s.findtext('GBSeq_accession-version'),route=route,end=r['tEnd'],start=r['tStart'],exact_anchor_each_side=max([k for k in range(1,51) if tag(edges[route],k) in read],default=0),tail=tail,leading_tail_A=len(tail)-len(tail.lstrip('A')),genomic_next20=ref(r['tEnd'],r['tEnd']+20).decode(),library=quals.get('clone_lib',''),tissue=quals.get('tissue_type',''),stage=quals.get('dev_stage',''),definition=s.findtext('GBSeq_definition')))
    assert len(rows)==len(records)==8
    write(rows,'molecules')
def cortex():
    rows=[];hits=[]
    probes={k:tag(e,12) for k,e in edges.items()};probes['A']=ref(109459930,109459954)
    pattern=re.compile(b'|'.join(list(probes.values())+[rc(v) for v in probes.values()]))
    for r in pd.read_table(P.parent/'e145_cortex_pacbio_manifest.tsv').itertuples():
        counts=Counter();n=0
        with gzip.open(P.parent/'e145_cortex_pacbio_reads'/r.filename) as f:
            while head:=f.readline():
                read=f.readline().strip();plus=f.readline();quality=f.readline().strip()
                assert head.startswith(b'@') and plus.startswith(b'+') and len(read)==len(quality)
                n+=1
                if not pattern.search(read):continue
                for route,word in probes.items():
                    if word not in read and rc(word) not in read:continue
                    oriented=read if word in read else rc(read)
                    counts[route]+=1
                    hits.append(dict(run=r.run,record=head.split()[0].decode(),route=route,span_both_flanks=ref(109459796,109459816) in oriented and ref(109460161,109460181) in oriented,extends_beyond_short=ref(109460441,109460465) in oriented))
        assert n==r.spots
        rows.append(dict(run=r.run,population=r.population,records=n,**{k:counts[k] for k in probes}))
    write(rows,'cortex');pd.DataFrame(hits,columns=['run','record','route','span_both_flanks','extends_beyond_short']).to_csv(P/'fetal_clone_cortex_hits.tsv',sep='\t',index=False)
if __name__=='__main__':clones();cortex()
