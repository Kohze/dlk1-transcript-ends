"""Score held-out contiguous read starts in the shared terminal sequence of Dlk1."""
import numpy as np
import pandas as pd
from fetal_end_models import HERE,A,models,compatible,fit
from fetal_clone_models import variants as clones

START=109460117
END=109463336
READ=100
def run():
    native=models()
    chosen={k:native[k] for k in ['M21','short_C2','free_both','RefSeq_added']}
    chosen['clone_C2']=clones['109460622_C2']
    for routes in [('A',),('B',),('A','B'),('A','C2'),('B','C2'),('A','B','C2')]:
        tx=list(native['M21'])
        for route,ex in native['M21']:
            if route in routes:
                extra=(route,(*ex[:-1],(ex[-1][0],109460622)))
                if extra not in tx:tx.append(extra)
        chosen['clone_'+'+'.join(routes)]=tx
    for label in ['short_C2','free_both']:
        chosen[label+'+clone_A+B+C2']=list(dict.fromkeys(native[label]+chosen['clone_A+B+C2']))
    from fetal_position_clones import measured
    observed_A=measured()
    assert observed_A
    for label in ['M21','free_both']:
        chosen[label+'+mapped_A']=list(dict.fromkeys(native[label]+observed_A))
    score_positions(chosen,'M21','fetal_position')

def score_positions(chosen,baseline_model,prefix,edges=None,fold_weights=None):
    info=pd.read_table(A/'dlk1_bam_sources.tsv')
    starts=np.arange(START,END-READ+1)
    if edges is None:
        edges=np.unique(np.r_[starts[0],np.arange(START+100,starts[-1]+1,100),starts[-1]+1])
    widths=np.diff(edges)
    rows=[];scores=[]
    for r in info.itertuples():
        d=pd.read_table(HERE/(r.bam+'_fragments.tsv.gz'))
        d['fold']=[int(v[:8],16)%5 for v in d.fragment]
        x=d.groupby(['blocks','fold']).size().unstack(fill_value=0).reindex(columns=range(5),fill_value=0)
        blocks=[tuple(tuple(map(int,z.split('-'))) for z in v.split(',')) for v in x.index]
        tail=np.array([b[0][0] if len(b)==1 and b[0][1]-b[0][0]==READ else -1 for b in blocks])
        in_tail=(tail>=starts[0])&(tail<=starts[-1])
        test=[np.histogram(tail[in_tail],bins=edges,weights=x.loc[in_tail,i])[0] for i in range(5)]
        route=np.zeros(len(blocks),int)
        for j,b in enumerate(blocks):
            for left,right in zip(b,b[1:]):
                if left[1]==109459892 and min(left[1]-left[0],right[1]-right[0])>=8:
                    if right[0]==109460111:route[j]=1
                    if right[0]==109460117:route[j]=2
        for model,tx in chosen.items():
            raw=np.array([[compatible(b,e) for _,e in tx] for b in blocks]);mask,inv=np.unique(raw,axis=0,return_inverse=True)
            eff=np.array([sum(b-a for a,b in e)-READ+1 for _,e in tx])
            possible=np.column_stack([np.any([(a<=starts)&(starts+READ<=b) for a,b in ex],axis=0) for _,ex in tx])
            pos=np.add.reduceat(possible.astype(float),edges[:-1]-START,axis=0)
            pred=np.zeros(len(widths));loss=0;route_exp=0;route_obs=0;route_n=0
            names=np.array([r for r,e in tx])
            for i,n in enumerate(test):
                train=np.bincount(inv,weights=x.sum(axis=1)-x[i],minlength=len(mask))
                w=fit(mask,train,eff)
                if fold_weights is not None:
                    for (_,chain),weight in zip([tx[j] for j in np.flatnonzero(names=='C2')],w[names=='C2']):
                        fold_weights.append(dict(bam=r.bam,tissue=r.tissue,age=r.age,fold=i,
                                                 model=model,end=chain[-1][1],share=weight/w[names=='C2'].sum()))
                q=pos@w;q/=q.sum();assert (q>0).all()
                pred+=n.sum()*q;loss-=n@np.log(q)
                nr=x.loc[route>0,i].sum();route_n+=nr;route_obs+=x.loc[route==2,i].sum()
                route_exp+=nr*w[names=='C2'].sum()/w[np.isin(names,['C','C2'])].sum()
            obs=np.sum(test,axis=0);n=obs.sum()
            for left,right,actual,expected in zip(edges,edges[1:],obs,pred):
                rows.append(dict(bam=r.bam,tissue=r.tissue,age=r.age,model=model,start=left,end=right,observed=actual,expected=expected))
            scores.append(dict(bam=r.bam,tissue=r.tissue,age=r.age,model=model,n=n,tv=50*abs(obs-pred).sum()/n,logloss=loss/n,route_error=100*abs(route_exp-route_obs)/route_n,c2_pred=100*route_exp/route_n))
    bins=pd.DataFrame(rows);baseline=bins[bins.model==baseline_model].copy()
    for r in info.itertuples():
        tr=baseline[baseline.tissue!=r.tissue];assert tr.bam.nunique()==4
        profile=tr.pivot(index='bam',columns='start',values='observed')+.5
        share=profile.div(profile.sum(axis=1),axis=0).mean().to_numpy()
        v=baseline[baseline.bam==r.bam].copy();obs=v.observed.to_numpy();n=obs.sum()
        v['model']='opposite_tissue';v['expected']=share*n
        bins=pd.concat([bins,v],ignore_index=True)
        scores.append(dict(bam=r.bam,tissue=r.tissue,age=r.age,model='opposite_tissue',n=n,tv=50*abs(obs/n-share).sum(),logloss=-obs@np.log(share)/n))
    out=pd.DataFrame(scores);bins.to_csv(HERE/(prefix+'_bins.tsv'),sep='\t',index=False);out.to_csv(HERE/(prefix+'_scores.tsv'),sep='\t',index=False)
    print(out.groupby('model')[['tv','logloss','route_error']].mean().round(4));print(out[out.model==baseline_model][['tissue','age','n']])
if __name__=='__main__':run()
