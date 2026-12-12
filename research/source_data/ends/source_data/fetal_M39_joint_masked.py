"""Refit proximal C2 models after removing all reads crossing either diagnostic acceptor."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_end_models import compatible, fit
from fetal_postnatal_M39 import native

root = Path(__file__).resolve().parent
base = native()
c2, = [e for route,e in base if route=='C2']
ends = [('C2',(*c2[:-1],(c2[-1][0],pos))) for pos in [109460381,109460622]]
manifest = pd.read_table(root/'fetal_M39_position_scores.tsv').drop_duplicates('bam')
rows=[]
for lib in manifest.itertuples():
    counts = pd.read_table(root/(lib.bam+'_fragments.tsv.gz')).blocks.value_counts()
    blocks = [tuple(tuple(map(int,block.split('-'))) for block in value.split(',')) for value in counts.index]
    def edges(b,anchor):
        return {r[0] for l,r in zip(b,b[1:]) if l[1]==109459892 and min(l[1]-l[0],r[1]-r[0])>=anchor}
    junctions = {109460111,109460117}
    keep = [not (edges(b,1)&junctions) for b in blocks]
    c,c2count = [sum(n for b,n in zip(blocks,counts) if pos in edges(b,8)) for pos in sorted(junctions)]
    for model,tx in [('381',base+ends[:1]),('622',base+ends[1:]),('both',base+ends)]:
        raw = np.array([[compatible(b,e) for _,e in tx] for b in blocks])
        mat,idx = np.unique(raw, axis=0,return_inverse=True)
        n = np.bincount(idx,weights=counts*np.array(keep),minlength=len(mat))
        eff = np.array([sum(b-a for a,b in e)-99 for _,e in tx])
        # Sampling opportunities after conditioning on a read avoiding the masked junctions.
        available = []
        for (_,chain),length in zip(tx,eff):
            offset=0
            removed=set()
            for left,right in zip(chain,chain[1:]):
                offset+=left[1]-left[0]
                if left[1]==109459892 and right[0] in junctions:
                    removed.update(range(max(0,offset-99),min(length,offset)))
            available.append(length-len(removed))
        routes = np.array([form for form,e in tx])
        for label,opportunities in [('original',eff),('conditioned',np.array(available))]:
            for initial in [.1,1,10]:
                w=fit(mat,n,opportunities,np.where(routes=='C2',initial,1.))
                pred=100*w[routes=='C2'].sum()/w[np.isin(routes,['C2','C'])].sum()
                rows.append(dict(bam=lib.bam,tissue=lib.tissue,age=lib.age,model=model,mask_length=label,initial=initial,
                                 excluded=counts[~np.array(keep)].sum(),c=c,c2=c2count,
                                 observed=100*c2count/(c+c2count),predicted=pred))
d=pd.DataFrame(rows)
d.to_csv(root/'fetal_M39_joint_masked.tsv',sep='\t',index=False)
print(d[d.model.eq('both') & d.mask_length.eq('conditioned')].pivot(index=['bam','observed'],columns='initial',values='predicted').round(1))
