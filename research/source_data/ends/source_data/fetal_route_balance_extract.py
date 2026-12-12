"""Retrieve exact junction counts for the two brain regions in both RNA series."""
from pathlib import Path
from io import StringIO
import pandas as pd
import requests

root=Path(__file__).resolve().parent
runs=pd.read_table(root/'fetal_route_balance_runs.tsv')
routes={'up1':(109453727,109454984),'up2':(109455049,109455492),'up3':(109455624,109458073),
        'B':(109459893,109460045),'D':(109459833,109460111),'D2':(109459833,109460117),
        'C':(109459893,109460111),'C2':(109459893,109460117)}
res=requests.get('https://snaptron.cs.jhu.edu/srav1m/snaptron',params={
    'regions':'chr12:109453720-109460120','fields':'chromosome,start,end,strand,samples',
    'sids':','.join(runs.rail_id.astype(str))},timeout=90)
res.raise_for_status()
raw=pd.read_table(StringIO(res.text))
out=runs.copy()
for label,(a,b) in routes.items():
    record,=raw.loc[(raw.chromosome=='chr12')&(raw.strand=='+')&(raw.start==a)&(raw.end==b),'samples']
    counts=dict(tuple(map(int,v.split(':'))) for v in record.strip(',').split(','))
    out[label]=out.rail_id.map(counts).fillna(0).astype(int)
for start,label in [(109459893,'C_other'),(109459833,'D_other')]:
    counts=pd.Series(0,index=out.index,dtype=int)
    known=[end for donor,end in routes.values() if donor==start]
    for record in raw.loc[(raw.chromosome=='chr12')&(raw.strand=='+')&(raw.start==start)&~raw.end.isin(known),'samples']:
        calls=dict(tuple(map(int,v.split(':'))) for v in record.strip(',').split(','))
        counts+=out.rail_id.map(calls).fillna(0).astype(int)
    out[label]=counts
out.to_csv(root/'fetal_route_balance_counts.tsv',sep='\t',index=False)

# Preserve each observed acceptor so that the aggregated residual can be audited.
long=[]
for r in raw[(raw.chromosome=='chr12')&(raw.strand=='+')&raw.start.isin([109459893,109459833])].itertuples(index=False):
    calls=dict(tuple(map(int,v.split(':'))) for v in r.samples.strip(',').split(','))
    counts=runs.rail_id.map(calls).fillna(0).astype(int)
    if counts.sum():
        long.append(runs.assign(donor=r.start,acceptor=r.end,reads=counts))
pd.concat(long,ignore_index=True).to_csv(root/'fetal_donor_acceptor_run_counts.tsv.gz',sep='\t',index=False)
