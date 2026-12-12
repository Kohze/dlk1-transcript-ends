"""Fragment observed P7 exon chains and test transcript abundance against known input mixtures."""
from collections import Counter
import itertools
import numpy as np
import pandas as pd
from fetal_end_models import HERE,models,compatible,fit
from fetal_position_clones import measured

def windows(ex,read):
    # A complete enumeration of supports in transcript coordinates avoids Monte Carlo variability.
    starts=np.r_[0,np.cumsum([b-a for a,b in ex])]
    for i in range(starts[-1]-read+1):
        left=starts.searchsorted(i,side='right')-1;right=starts.searchsorted(i+read,side='left')-1
        yield tuple((a+max(0,i-starts[j]), b-max(0,starts[j+1]-i-read)) for j,(a,b) in enumerate(ex[left:right+1],int(left)))

def run():
    native=models()
    observed=pd.read_table(HERE/'fetal_postnatal_p7_reads.tsv')
    obs=[]
    for r in observed.itertuples():
        ex=tuple(tuple(map(int,v.split('-'))) for v in r.exons.split(','))
        js={(v[1],w[0]) for v,w in zip(ex,ex[1:])}
        if r.route!='unknown' and (109458215,109459606) in js:obs.append((r.route,ex,r.gsm))
    groups=Counter((k,ex) for k,ex,gsm in obs)
    calls=Counter(k for k,ex,gsm in obs)
    assert calls['C']==4 and calls['C2']==14
    records=[]
    for counter in ['observed','C_native','C2_native','both_native']:
        src=Counter()
        for (k,ex),n in groups.items():
            if k in ['C','C2'] and counter in [k+'_native','both_native']:
                end=dict(C=109460381,C2=109463336)[k]
                ex=(*ex[:-1],(ex[-1][0],end))
            src[k,ex]+=n
        pool={k:Counter() for k in calls}
        for (k,ex),n in src.items():
            for support in windows(ex,100):pool[k][support]+=n
        supports=sorted(set(itertools.chain.from_iterable(pool.values())))
        names=list(pool);raw=np.array([[pool[k].get(s,0) for k in names] for s in supports],dtype=float)
        assert raw.sum()==sum((sum(b-a for a,b in ex)-99)*n for (_,ex),n in src.items())
        chosen={'M21':native['M21'],'crossed':native['free_both'],'crossed_mapped_A':list(dict.fromkeys(native['free_both']+measured())),'source_catalogue':list(src)}
        for label,tx in chosen.items():
            compat=np.array([[compatible(s,ex) for _,ex in tx] for s in supports])
            mask,inv=np.unique(compat,axis=0,return_inverse=True)
            eff=np.array([sum(b-a for a,b in ex)-99 for _,ex in tx])
            route=np.array([k for k,_ in tx])
            for fraction in [.1,.2,.3,.4,.5,.6,.7,calls['C2']/(calls['C2']+calls['C']),.8,.9]:
                mult=np.array([(calls['C']+calls['C2'])*fraction/calls[k] if k=='C2' else (calls['C']+calls['C2'])*(1-fraction)/calls[k] if k=='C' else 1 for k in names])
                obs_counts=raw@mult
                counts=np.bincount(inv,weights=obs_counts,minlength=len(mask));w=fit(mask,counts,eff)
                predicted=w[route=='C2'].sum()/w[np.isin(route,['C','C2'])].sum()
                records.append(dict(structure=counter,catalogue=label,true_share=fraction,predicted=predicted,compatible_fraction=counts[mask.any(axis=1)].sum()/counts.sum(),source_reads=len(obs),source_forms=len(src),catalogue_forms=len(tx)))
    z=pd.DataFrame(records);z.to_csv(HERE/'fetal_postnatal_fragment_benchmark.tsv',sep='\t',index=False)
    print(z[np.isclose(z.true_share,14/18)].pivot(index='structure',columns='catalogue',values='predicted').round(3))
    oracle=z[z.catalogue=='source_catalogue']
    print('oracle max error pp',100*(oracle.predicted-oracle.true_share).abs().max())
if __name__=='__main__':run()
