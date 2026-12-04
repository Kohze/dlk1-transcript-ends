"""Audit differing local splice forms within deposited sample and cell barcode assignments."""
from itertools import combinations
import numpy as np
import pandas as pd
from fetal_postnatal_chains import HERE
def run():
    x=pd.read_table(HERE/'fetal_postnatal_chain_audit.tsv.gz')
    x=x[(x.source=='Assigned ONT')&(x.route!='unknown')].copy()
    out=[]
    for (sample,barcode),v in x.groupby(['sample','barcode']):
        for a,b in combinations(v.itertuples(),2):
            assert a.cluster==b.cluster
            if a.route==b.route:continue
            u,vv=a.umi,b.umi
            h=sum(i!=j for i,j in zip(u,vv)) if len(u)==len(vv) else np.nan
            out.append(dict(sample=sample,barcode=barcode,cluster=a.cluster,read1=a.read,read2=b.read,umi1=u,umi2=vv,hamming=h,route1=a.route,route2=b.route,end1=a.route_end,end2=b.route_end,cluster1=a.poly_a,cluster2=b.poly_a,same_PAS=a.poly_a==b.poly_a,upstream_both=a.upstream_spliced and b.upstream_spliced))
    pairs=pd.DataFrame(out);pairs.to_csv(HERE/'fetal_postnatal_cell_pairs.tsv',sep='\t',index=False)
    print(pairs[['sample','route1','route2','end1','end2','same_PAS','hamming','upstream_both']].to_string(index=False))
    merged=HERE/'fetal_postnatal_allinfo_reads.tsv.gz'
    selected={'P21_SC_M1_HIPP':'ACATTTCTCGGTCACG','P56_SC_M1_STRI':'TTCTTCCGTCCTCCTA'}
    raw=pd.read_table(merged) if merged.exists() else pd.concat([pd.read_table(HERE.parent/'dlk1_postnatal_allinfo'/(s+'.tsv')) for s in selected])
    raw=raw.merge(x[['sample','read','route']],on=['sample','read'],validate='one_to_one')
    pair=raw[raw.barcode==raw['sample'].map(selected)]
    assert len(pair)==4 and pair.groupby('sample').umi.nunique().eq(2).all() and pair.groupby('sample').poly_a.nunique().eq(1).all()
    for r in pair.itertuples():
        bed=pd.read_table(HERE/('fetal_postnatal_barcode_bed_'+r.sample+'.tsv')).set_index('read')
        rec=bed.loc[r.read]
        blocks=','.join(f'{int(a)-1}-{b}' for _,a,b,_ in (v.split('_') for v in r.exons.split(';%;') if v))
        assert rec.exons==blocks and rec.route==r.route
    pair.to_csv(HERE/'fetal_postnatal_cell_pair.tsv',sep='\t',index=False)
if __name__=='__main__':run()
