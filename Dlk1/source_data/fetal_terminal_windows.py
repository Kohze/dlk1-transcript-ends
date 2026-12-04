"""Check whether regional Dlk1 coverage changes depend on one terminal window."""
from fetal_terminal_external import HERE,START,END
import pandas as pd
def main():
    d=pd.read_table(HERE/'fetal_terminal_external_bins.tsv.gz')
    m=pd.read_table(HERE/'fetal_terminal_external_samples.tsv').set_index('external_id')
    def avg(a,b):
        x=d[(d.start>=START+a)&(d.end<=START+b)]
        assert x.start.min()==START+a and x.end.max()==START+b
        return x.groupby('external_id').base_sum.sum()/(b-a)
    rows=[]
    for a,b in [(0,100),(100,200),(0,264)]:
        prox=avg(a,b)
        for c,e in [(600,1400),(1400,2200),(2200,END-START)]:
            v=m.assign(p=prox,x=avg(c,e)/prox.where(prox>0))
            for tissue in ['forebrain','hindbrain']:
                q=v[(v.tissue==tissue)&v.age.isin(['P0','P14']) & (v.p>=5)].groupby('age').x.agg(['median','size'])
                rows.append(dict(tissue=tissue,prox_start=a,prox_end=b,dist_start=c,dist_end=e,n0=q.at['P0','size'],n14=q.at['P14','size'],fold=q.at['P14','median']/q.at['P0','median']))
    z=pd.DataFrame(rows);z.to_csv(HERE/'fetal_terminal_window_sensitivity.tsv',sep='\t',index=False)
    print(z.groupby('tissue').fold.agg(['min','max']))
if __name__=='__main__':main()
