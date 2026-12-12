"""Refit the eight fetal libraries to versioned GENCODE M39 structures in mm10 coordinates."""
import gzip,json
from pathlib import Path
import pandas as pd
from fetal_end_models import HERE,main as compare
from fetal_postnatal_chains import classify
def native():
    track='wgEncodeGencodeCompVM39'
    f=HERE/('fetal_postnatal_'+track+'.json')
    if not f.exists():
        import requests
        r=requests.get('https://api.genome.ucsc.edu/getData/track',params=dict(genome='mm39',track=track,chrom='chr12',start=109418700,end=109429300),timeout=30)
        r.raise_for_status();f.write_bytes(r.content)
    tx=[r for r in json.loads(f.read_text())[track] if r['name2']=='Dlk1']
    gtf=HERE/'fetal_postnatal_M39_locus.gtf'
    if gtf.exists():
        from collections import defaultdict
        import re
        official=defaultdict(list)
        for line in gtf.read_text().splitlines():
            v=line.split('\t')
            if len(v)==9 and v[2]=='exon':
                name=re.search(r'transcript_id "([^"]+)',v[8])[1]
                official[name].append((int(v[3])-1,int(v[4])))
        assert official=={v['name']:list(zip(map(int,v['exonStarts'].strip(',').split(',')),map(int,v['exonEnds'].strip(',').split(',')))) for v in tx}
    lo=min(r['txStart'] for r in tx);hi=max(r['txEnd'] for r in tx);assert 109418700<=lo<hi<=109429300
    deltas=[]
    chain=HERE.parent/'reference_tables/mm39ToMm10.over.chain.gz'
    if not chain.exists():chain=HERE/chain.name
    with gzip.open(chain,'rt') as stream:
        active=False
        for line in stream:
            v=line.split()
            if not v:continue
            if v[0]=='chain':
                active=v[2]==v[7]=='chr12' and v[4]==v[9]=='+' and int(v[5])<=lo and int(v[6])>=hi
                if active:x=int(v[5]);y=int(v[10])
            elif active:
                n=int(v[0])
                if x<=lo and x+n>=hi:deltas.append(y-x)
                if len(v)==3:x+=n+int(v[1]);y+=n+int(v[2])
    assert len(deltas)==1
    offset=deltas[0];rows=[];models=[]
    for r in tx:
        ex=tuple((a+offset,b+offset) for a,b in zip(map(int,r['exonStarts'].strip(',').split(',')),map(int,r['exonEnds'].strip(',').split(','))))
        route=classify(ex)['route']
        rows.append(dict(transcript=r['name'],route=route,end=ex[-1][1],offset=offset,exons=','.join(f'{a}-{b}' for a,b in ex)))
        models.append((route,ex))
    tab=pd.DataFrame(rows);tab.to_csv(HERE/'fetal_postnatal_M39_models.tsv',sep='\t',index=False)
    print(tab[['transcript','route','end']].to_string(index=False),flush=True)
    return models
def run():
    base=native()
    variants={}
    c2=[ex for k,ex in base if k=='C2']
    assert len(c2)==1
    ex=c2[0]
    from fetal_end_models import models as original
    m21=original()['M21']
    short_a=[v for v in base if v[0]=='A' and v[1][-1][1]==109460624]
    assert len(short_a)==1
    def swap_routes(background,donor):
        return [v for v in background if v[0] not in ['C','C2']]+[v for v in donor if v[0] in ['C','C2']]
    for name,catalogue in [('M39',base),('M39_without_short_A',[v for v in base if v not in short_a]),('M21',m21),('M21_with_short_A',m21+short_a),('M21_M39_starts',swap_routes(m21,base)),('M39_M21_starts',swap_routes(base,m21))]:
        variants[name+'_native']=catalogue
        rn=[chain for label,chain in catalogue if label=='C2']
        assert len(rn)==1
        e=rn[0]
        for end in [109460381,109460622]:
            variants[name+'_C2_'+str(end)]=catalogue+[('C2',(*e[:-1],(e[-1][0],end)))]
    compare(variants,'fetal_postnatal_M39')
if __name__=='__main__':run()
