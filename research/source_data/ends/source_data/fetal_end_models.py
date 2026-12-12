"""Compare transcript-end hypotheses using the same fetal alignments and held-out junction reads."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
A=HERE if HERE.name=='source_data' else HERE.parent
def models():
    d=pd.read_table(A/'dlk1_annotation.tsv')
    native=[]
    for r in d.itertuples():
        ex=tuple((int(v.split('-')[0])-1,int(v.split('-')[1])) for v in r.exons1.split(','))
        native.append((r.form,ex))
    start=sorted({ex[0][0] for route,ex in native if route in ['C','C2']})
    end=sorted({ex[-1][1] for route,ex in native if route in ['C','C2']})
    out={}
    for m in ['M21','free_start','long_C','short_C2','free_end','free_both']:
        tx=list(native)
        for route,e in native:
            if route not in ['C','C2']:continue
            for l in start if m in ['free_start','free_both'] else [e[0][0]]:
                for r in end if (m in ['free_end','free_both'] or (m=='long_C' and route=='C') or (m=='short_C2' and route=='C2')) else [e[-1][1]]:
                    v=(route,((l,e[0][1]),*e[1:-1],(e[-1][0],r)))
                    if v not in tx:tx.append(v)
        out[m]=tx
    augmented=list(native)
    refseq=HERE/'dlk1_mm10_refseq.json' if HERE.name=='source_data' else A/'dlk1_adrenal_pacbio/dlk1_mm10_refseq.json'
    records=json.loads(refseq.read_text('utf8'))
    for tx in records['ncbiRefSeq']:
        if tx['name2']!='Dlk1' or tx['strand']!='+':continue
        ex=tuple(zip(map(int,tx['exonStarts'].strip(',').split(',')),map(int,tx['exonEnds'].strip(',').split(','))))
        edges={(a[1],b[0]) for a,b in zip(ex,ex[1:])}
        for name,right in [('C',109460111),('C2',109460117)]:
            if (109459892,right) in edges and (name,ex) not in augmented:augmented.append((name,ex))
    assert len(augmented)>len(native)
    out['RefSeq_added']=augmented
    return out
def compatible(blocks,ex):
    for i in range(len(ex)-len(blocks)+1):
        for j,(left,right) in enumerate(blocks):
            a,b=ex[i+j]
            if left<a or right>b or (j and left!=a) or (j+1<len(blocks) and right!=b):break
        else:return True
    return False
def fit(mask,counts,eff,initial=None):
    keep=(counts>0)&mask.any(axis=1)
    x=mask[keep].astype(float);n=counts[keep]; n=n/n.sum()
    # Mixture over fragment counts. Within each transcript all valid 100-nt starts are equiprobable.
    likelihood=x/eff
    w=np.ones(len(eff)) if initial is None else initial.copy()
    w=w/w.sum()
    for it in range(50000):
        nxt=w*((n/np.maximum(likelihood@w,1e-250))@likelihood)
        if np.max(np.abs(nxt-w))<1e-10:break
        change=np.max(np.abs(nxt-w));w=nxt
    else:
        # Flat directions may leave the split between indistinguishable models unresolved.
        assert change<1e-6
    return nxt/eff
def main(variants=None,prefix="fetal"):
    variants=models() if variants is None else variants;rows=[];fds=[];masked=[]
    info=pd.read_table(A/'dlk1_bam_sources.tsv').merge(pd.read_table(A/'dlk1_model_junction_comparison.tsv')[['biosample','rsem_C2_pct']],on='biosample',validate='one_to_one')
    for s in info.itertuples():
        d=pd.read_table(HERE/(s.bam+'_fragments.tsv.gz'))
        d['fold']=[int(v[:8],16)%5 for v in d.fragment]
        x=d.groupby(['blocks','fold']).size().unstack(fill_value=0).reindex(columns=range(5),fill_value=0)
        blocks=[tuple(tuple(map(int,z.split('-'))) for z in v.split(',')) for v in x.index]
        test_route=[]
        for bs in blocks:
            js=[(a[1],b[0]) for a,b in zip(bs,bs[1:]) if a[1]-a[0]>=8 and b[1]-b[0]>=8]
            test_route.append('C' if (109459892,109460111) in js else 'C2' if (109459892,109460117) in js else '-')
        route=np.array(test_route)
        for m,tx in variants.items():
            raw=np.array([[compatible(b,e) for _,e in tx] for b in blocks])
            mat,inverse=np.unique(raw,axis=0,return_inverse=True)
            eff=np.array([sum(b-a for a,b in e)-99 for _,e in tx])
            names=np.array([r for r,e in tx]);pred=[];truth=[];sz=[]
            for fold in range(5):
                train=np.bincount(inverse,weights=x.sum(axis=1)-x[fold],minlength=len(mat))
                w=fit(mat,train,eff)
                share=w[names=='C2'].sum()/w[np.isin(names,['C','C2'])].sum()
                c2=int(x[fold].values[route=='C2'].sum());c=int(x[fold].values[route=='C'].sum())
                fds.append(dict(bam=s.bam,model=m,fold=fold,predicted=share,test_C=c,test_C2=c2))
                pred.append(share);truth.append(c2);sz.append(c+c2)
            if m in ['M21','free_both']:
                any_route=np.array([any((a[1],b[0]) in [(109459892,109460111),(109459892,109460117)] for a,b in zip(bs,bs[1:])) for bs in blocks])
                train=np.bincount(inverse,weights=x.sum(axis=1)*(~any_route),minlength=len(mat))
                for odds in [.1,1,10]:
                    initial=np.where(names=='C2',odds,1.)
                    w=fit(mat,train,eff,initial)
                    masked.append(dict(bam=s.bam,model=m,start_odds=odds,masked_predicted=100*w[names=='C2'].sum()/w[np.isin(names,['C','C2'])].sum()))
            observed=100*sum(truth)/sum(sz);q=100*np.average(pred,weights=sz)
            pred=np.clip(pred,1e-8,1-1e-8)
            loss=-np.sum(np.array(truth)*np.log(pred)+(np.array(sz)-truth)*np.log(1-pred))/sum(sz)
            rows.append(dict(bam=s.bam,biosample=s.biosample,tissue=s.tissue,age=s.age,model=m,models=len(tx),retained_reads=len(d),compatible=int(x.sum(axis=1).values[raw.any(axis=1)].sum()),informative=sum(sz),observed=observed,predicted=q,archive_RSEM=s.rsem_C2_pct,absolute_error=abs(q-observed),heldout_logloss=loss))
    z=pd.DataFrame(rows);z.to_csv(HERE/f'{prefix}_end_model_test.tsv',sep='\t',index=False)
    if masked:pd.DataFrame(masked).to_csv(HERE/f'{prefix}_masked_junction_sensitivity.tsv',sep='\t',index=False)
    pd.DataFrame(fds).to_csv(HERE/f'{prefix}_end_model_folds.tsv',sep='\t',index=False)
    print(z.pivot(index=['tissue','age','bam','informative','observed','archive_RSEM'],columns='model',values='predicted').to_string());print(z.groupby('model')[['absolute_error','heldout_logloss']].mean())
if __name__=='__main__':main()
