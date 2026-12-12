"""Conditional estimates of C-versus-C2 endpoint preference in the external read series."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp
from scipy.optimize import brentq

root=Path(__file__).resolve().parent
def conditional_counts(z,group):
    # Condition on route and end totals separately in each library. The common odds
    # ratio exponentially tilts the null distribution of the summed C/site-2 count.
    dist=np.ones(1); observed=0; base=0; informative=0
    for _,g in z.groupby(group):
        n=len(g); c=(g.route=='C').sum(); late=(g.site==2).sum()
        k=np.arange(max(0,c+late-n),min(c,late)+1)
        def choose(n,r):return gammaln(n+1)-gammaln(r+1)-gammaln(n-r+1)
        logp=choose(late,k)+choose(n-late,c-k)
        dist=np.convolve(dist,np.exp(logp-logsumexp(logp)))
        base+=k[0];observed+=((g.route=='C') & (g.site==2)).sum()
        informative+=len(k)>1
    k=base+np.arange(len(dist))
    return k,dist,observed,informative

def estimate(z,group):
    k,dist,observed,informative=conditional_counts(z,group)
    base=k[0]
    def probs(log_odds):
        w=np.log(dist)+k*log_odds
        return np.exp(w-logsumexp(w))
    p=dist[dist<=dist[observed-base]*(1+1e-8)].sum()
    est=lo=hi=np.nan
    if len(k)>1:
        est=0 if observed==k.min() else np.inf if observed==k.max() else np.exp(brentq(lambda x:probs(x)@k-observed,-50,50))
        lo=0 if observed==k.min() else np.exp(brentq(lambda x:probs(x)[k>=observed].sum()-.025,-50,50))
        hi=np.inf if observed==k.max() else np.exp(brentq(lambda x:probs(x)[k<=observed].sum()-.025,-50,50))
    return dict(informative=informative,odds=est,lower=lo,upper=hi,p=min(1.,p))
def main():
    raw=pd.read_table(root/'fetal_adrenal_raw_ends.tsv.gz')
    manifest=root/'fetal_adrenal_end_manifest.tsv'
    m=pd.read_table(manifest if manifest.exists() else root.parent/'dlk1_adrenal_pacbio_manifest.tsv')
    if not manifest.exists():m.to_csv(manifest,sep='\t',index=False)
    raw=raw.merge(m[['accession','summary']],left_on='file',right_on='accession',validate='many_to_one')
    raw['series']=np.where(raw.summary.str.contains('adult'),'Adult adrenal','P4 adrenal')
    brain=pd.read_table(root/'fetal_postnatal_encode_linkage.tsv.gz').query("file in ['ENCFF684SJA','ENCFF386VRI']").copy()
    brain['series']=brain.file.map({'ENCFF684SJA':'Embryo brain PB','ENCFF386VRI':'Embryo brain ONT'})
    p7=pd.read_table(root/'fetal_postnatal_p7_reads.tsv').rename(columns={'end':'end0','gsm':'file'}).assign(series='P7 brain')
    counted=[];estimates=[]
    for source,data in [('P7',p7),('embryo',brain),('adrenal',raw)]:
        data=data[data.route.isin(['C','C2'])].copy()
        rules={'processed':np.ones(len(data),dtype=bool)} if source=='P7' else {
            'strict':data.outer_agrees & (data.route==data.route24),
            '12-base':data.route.notna(),
            'tailed':data.outer_agrees & (data.route==data.route24) & (data.tail_As>=8)}
        for rule,mask in rules.items():
            for width in [0,5,15,20,25,30]:
                subset=data[mask].copy()
                subset['site']=np.select([(subset.end0-e).abs()<=width for e in [109460638,109460700]],[1,2],default=0)
                for (series,file),g in subset.groupby(['series','file']):
                    for route in ['C','C2']:
                        v=g[g.route==route]
                        counted.append(dict(series=series,file=file,route=route,rule=rule,width=width,
                            first=(v.site==1).sum(),second=(v.site==2).sum(),outside=(v.site==0).sum()))
                for series,g in subset.groupby('series'):
                    z=g[g.site>0]
                    estimates.append(dict(series=series,rule=rule,width=width,n=len(z),**estimate(z,'file')))
                if source=='adrenal':
                    z=subset[subset.site>0]
                    estimates.append(dict(series='All adrenal',rule=rule,width=width,n=len(z),**estimate(z,'file')))
    # Given the total C/site-2 count, a common route effect cancels between series.
    # This compares their within-library associations without pooling the margins.
    contrasts=[]
    for width in [15,20,25,30]:
        v=raw[raw.outer_agrees & (raw.route==raw.route24) & raw.route.isin(['C','C2'])].copy()
        w=p7[p7.route.isin(['C','C2'])].copy()
        for frame in [v,w]:
            frame['site']=np.select([(frame.end0-e).abs()<=width for e in [109460638,109460700]],[1,2],default=0)
        for omit in ['none',*sorted(w.file.unique())]:
            u,pu,obs_u,_=conditional_counts(w[(w.site!=0)&(w.file!=omit)],'file')
            t,pt,obs_t,_=conditional_counts(v[v.site!=0],'file')
            probs=pu*np.interp(obs_u+obs_t-u,t,pt,left=0,right=0)
            probs/=probs.sum()
            obs_prob=probs[u==obs_u].item()
            contrasts.append(dict(width=width,omit=omit,p=probs[probs<=obs_prob*(1+1e-8)].sum(),support=(probs>0).sum()))
    pd.DataFrame(contrasts).to_csv(root/'fetal_adrenal_site_heterogeneity.tsv',sep='\t',index=False)
    counts=pd.DataFrame(counted)
    estimates=pd.DataFrame(estimates)
    counts.to_csv(root/'fetal_adrenal_site_counts.tsv',sep='\t',index=False)
    estimates.to_csv(root/'fetal_adrenal_site_estimates.tsv',sep='\t',index=False)
    print(estimates[(estimates.width==30)&(estimates.rule.isin(['strict','processed']))].round(4).to_string(index=False))
    print(counts[(counts.width==30)&(counts.rule.isin(['strict','processed']))].groupby(['series','route'])[['first','second','outside']].sum())
if __name__=='__main__':main()
