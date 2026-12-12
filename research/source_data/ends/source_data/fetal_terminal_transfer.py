"""Freeze Dlk1 transcript mixtures in source libraries before scoring target tissue profiles."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_end_models import HERE,models,compatible,fit
from fetal_position_test import START,END,READ
from fetal_position_clones import measured

def main():
    lib=pd.read_table(HERE/'fetal_end_model_test.tsv').query("model=='M21'").set_index('bam')
    count={}
    for bam in lib.index:
        d=pd.read_table(HERE/(bam+'_fragments.tsv.gz'))
        assert d.fragment.is_unique
        count[bam]=d.blocks.value_counts()
    count=pd.DataFrame(count).fillna(0)
    blocks=[tuple(tuple(map(int,p.split('-'))) for p in v.split(',')) for v in count.index]
    starts=np.arange(START,END-READ+1)
    edges=np.r_[starts[::100],starts[-1]+1]
    direct=np.array([v[0][0] if len(v)==1 and v[0][1]-v[0][0]==READ else -1 for v in blocks])
    observed=pd.DataFrame({bam:np.histogram(direct,bins=edges,weights=count[bam])[0] for bam in lib.index})
    native=models();clones=measured()
    variants={k:native[k] for k in ['M21','free_both']}
    variants.update({k+'+mapped_A':list(dict.fromkeys(tx+clones)) for k,tx in list(variants.items())})
    inputs={}
    for name,tx in variants.items():
        raw=np.array([[compatible(b,ex) for _,ex in tx] for b in blocks])
        mask,inv=np.unique(raw,axis=0,return_inverse=True)
        cls=count.groupby(inv).sum()
        cls=cls.div(cls.loc[mask.any(axis=1)].sum())
        eff=np.array([sum(b-a for a,b in ex)-READ+1 for _,ex in tx])
        allowed=np.column_stack([np.any([(a<=starts)&(starts+READ<=b) for a,b in ex],axis=0) for _,ex in tx])
        mass=np.add.reduceat(allowed.astype(float),edges[:-1]-START,axis=0)
        inputs[name]=(cls,mask,eff,mass)
    bins=[];scores=[]
    distal=edges[:-1]>=START+600
    for (t,age),target in lib.groupby(['tissue','age']):
        for protocol,source in [('other_tissue',lib[lib.tissue!=t]),('same_tissue_other_age',lib[(lib.tissue==t)&(lib.age!=age)])]:
            assert set(target.index).isdisjoint(source.index)
            preds={}
            for name,(cls,mask,eff,mass) in inputs.items():
                w=fit(mask,cls[source.index].sum(axis=1).to_numpy(),eff)
                p=mass@w;preds[name]=p/p.sum()
            obs=observed[source.index]
            preds['empirical']=obs.div(obs.sum()).mean(axis=1).to_numpy()
            for bam in target.index:
                y=observed[bam].to_numpy();q=y/y.sum()
                for name,p in preds.items():
                    scores.append(dict(bam=bam,tissue=t,age=age,protocol=protocol,model=name,n=int(y.sum()),distal_n=int(y[distal].sum()),distal_observed=100*q[distal].sum(),distal_pred=100*p[distal].sum(),tv=50*abs(p-q).sum(),prox_tv=50*abs(p[~distal]/p[~distal].sum()-q[~distal]/q[~distal].sum()).sum(),train=','.join(source.index)))
                    for a,b,val,pr in zip(edges,edges[1:],y,p):
                        bins.append(dict(bam=bam,tissue=t,age=age,protocol=protocol,model=name,start=a,end=b,n=int(val),probability=pr))
    z=pd.DataFrame(scores)
    z.to_csv(HERE/'fetal_terminal_transfer_scores.tsv',sep='\t',index=False)
    pd.DataFrame(bins).to_csv(HERE/'fetal_terminal_transfer_bins.tsv.gz',sep='\t',index=False)
    print(z.groupby(['protocol','model'])[['tv','prox_tv']].mean().round(2))
    print(z.query("protocol=='other_tissue' and model=='M21'")[['tissue','age','distal_n','n','distal_observed']].to_string(index=False))
    for k,g in z.groupby(['protocol','tissue']):
        v=g.pivot(index='bam',columns='model',values='tv')
        print(k,(v.free_both-v['free_both+mapped_A']).round(2).tolist())
if __name__=='__main__':main()
