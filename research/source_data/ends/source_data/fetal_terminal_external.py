"""Retrieve local base coverage for the independent Dlk1 organ-development series."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time
import fsspec
import numpy as np
import pandas as pd
import pybigtools
from fetal_end_models import HERE,A
BASE='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/base_sums/93/ERP108893'
START=109460117
END=109463336
def fetch(r,study='ERP108893'):
    url=f'{BASE.rsplit("/",2)[0]}/{study[-2:]}/{study}/{r.external_id[-2:]}/sra.base_sums.{study}_{r.external_id}.ALL.bw'
    for attempt in range(4):
        try:
            with fsspec.open(url,'rb',block_size=32768,cache_type='blockcache').open() as stream, pybigtools.open(stream) as w:
                assert w.chroms()['chr12']==120129022
                cov=np.asarray(w.values('chr12',START,END,fillna=0))
            break
        except (OSError,ValueError,RuntimeError) as error:
            if attempt==3:raise
            time.sleep(2**attempt)
    assert np.isfinite(cov).all() and (cov>=0).all()
    # Split exactly at the annotated short boundary and distal diagnostic start.
    edges=np.unique(np.r_[np.arange(START,END,100),109460381,START+600,END])
    return [dict(external_id=r.external_id,start=a,end=b,base_sum=int(cov[a-START:b-START].sum()),url=url) for a,b in zip(edges,edges[1:])]
def main():
    m=pd.read_table(A/'dlk1_independent_forms.tsv')
    assert m.unit.is_unique and m.external_id.is_unique
    with ThreadPoolExecutor(12) as pool:
        rows=[row for batch in pool.map(fetch,m.itertuples()) for row in batch]
    d=pd.DataFrame(rows)
    d.to_csv(HERE/'fetal_terminal_external_bins.tsv.gz',sep='\t',index=False)
    score(d,m)
def score(d,m):
    r=m.copy().set_index('external_id')
    for col,a,b in [('proximal',START,109460381),('distal',START+600,END),('full',START,END)]:
        k=d[d.start.ge(a)&d.end.le(b)].groupby('external_id').base_sum.sum()
        r[col]=k/(b-a)
    r['ratio']=r.distal/r.proximal.where(r.proximal>0)
    r.to_csv(HERE/'fetal_terminal_external_samples.tsv',sep='\t')
    q=r.query("phase=='embryo' and proximal>=5")
    print(q.groupby('tissue').ratio.agg(['count','median','min','max']).round(4))
    a=q[q.tissue.isin(['forebrain','liver'])].groupby(['age','tissue']).ratio.median().unstack()
    print(a.round(3))
if __name__=='__main__':main()
