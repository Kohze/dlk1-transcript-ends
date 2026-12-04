"""Vary read length and leave one P7 library out at its observed chain multiplicities."""
from collections import Counter
import numpy as np
import pandas as pd
from fetal_postnatal_fragment_benchmark import HERE,windows,compatible,fit,models
def main():
    z=pd.read_table(HERE/'fetal_postnatal_p7_reads.tsv')
    z=z[(z.route!='unknown')&z.exons.str.contains('109458215,109459606')].copy()
    libs=sorted(z.gsm.unique());rows=[]
    m39=pd.read_table(HERE/'fetal_postnatal_M39_models.tsv')
    recent=[(r.route,tuple(tuple(map(int,b.split('-'))) for b in r.exons.split(','))) for r in m39.itertuples()]
    c2=next(ex for k,ex in recent if k=='C2')
    recent_plus=recent+[('C2',(*c2[:-1],(c2[-1][0],109460622)))]
    for length in (50,75,100,150):
        counts=Counter()
        for (ex,lib),n in z.groupby(['exons','gsm']).size().items():
            chain=tuple(tuple(map(int,b.split('-'))) for b in ex.split(','))
            for support in windows(chain,length):counts[support,lib]+=n
        src=pd.Series(dict(counts)).unstack(fill_value=0)
        # Rows are exon-coordinate tuples, including reads spanning multiple splice junctions.
        for name,tx in [('M21',models()['M21']),('crossed',models()['free_both']),('M39',recent),('M39_plus_observed',recent_plus)]:
            mask=np.array([[compatible(s,ex) for _,ex in tx] for s in src.index])
            masks,inv=np.unique(mask,axis=0,return_inverse=True)
            eff=np.array([sum(b-a for a,b in ex)-length+1 for _,ex in tx])
            route=np.array([r for r,_ in tx])
            for label,choose in [('pooled',libs)]+[('omit_'+lib,[v for v in libs if v!=lib]) for lib in libs]+[(lib,[lib]) for lib in libs]:
                target=z[z.gsm.isin(choose)].route.value_counts()
                n2=target.get('C2',0);nc=target.get('C',0)
                c=np.bincount(inv,weights=src[choose].sum(axis=1),minlength=len(masks));w=fit(masks,c,eff)
                rows.append(dict(length=length,catalogue=name,subset=label,c=nc,c2=n2,truth=n2/(nc+n2),estimate=w[route=='C2'].sum()/w[np.isin(route,['C','C2'])].sum()))
    out=pd.DataFrame(rows);out.to_csv(HERE/'fetal_postnatal_length_sensitivity.tsv',sep='\t',index=False)
    print(out[out.subset=='pooled'].round(3))
    print(out[(out.length==100)&out.subset.str.startswith('omit')].round(3))
if __name__=='__main__':main()
