"""Recover eight mouse Dlk1 splice junctions and author cell annotations from GSE90047."""
import csv
import gzip
import io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import requests

root=Path(__file__).resolve().parent
study='SRP093634'
base='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra'
urls={ext:f'{base}/junctions/34/{study}/sra.junctions.{study}.ALL.{ext}.gz' for ext in ['MM','RR','ID']}
urls['MD']=f'{base}/metadata/34/{study}/sra.sra.{study}.MD.gz'
for platform in ['GPL13112','GPL17021']:
    urls[platform]=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE90nnn/GSE90047/matrix/GSE90047-{platform}_series_matrix.txt.gz'
def fetch(item):
    key,url=item
    response=requests.get(url,timeout=120)
    response.raise_for_status()
    return key,io.BytesIO(response.content)
with ThreadPoolExecutor(6) as pool:
    files=dict(pool.map(fetch,urls.items()))
geo=[]
for platform in ['GPL13112','GPL17021']:
    with gzip.open(files[platform],'rt',encoding='utf8') as f:
        rows=[next(csv.reader([line],delimiter='\t')) for line in f if line.startswith(('!Sample_geo_accession','!Sample_title','!Sample_characteristics_ch1'))]
    for values in zip(*[r[1:] for r in rows]):
        item={'platform':platform}
        for field,value in zip([r[0] for r in rows],values):
            if field=='!Sample_characteristics_ch1':
                name,_,value=value.partition(': ')
            else:name=field.removeprefix('!Sample_')
            item[name]=value
        geo.append(item)
runs=pd.read_table(files['ID'],compression='gzip')
md=pd.read_table(files['MD'],compression='gzip')[['rail_id','external_id','experiment_title','sample_acc']]
runs=runs.merge(md,on='rail_id',validate='one_to_one',how='left')
runs['geo_accession']=runs.experiment_title.str.extract(r'(GSM\d+)')
runs=runs.merge(pd.DataFrame(geo),on='geo_accession',validate='many_to_one',how='left')
assert runs.title.notna().all()
loc=pd.read_table(files['RR'],compression='gzip',usecols=['chromosome','strand','start','end'])
mapping={}
for donor,x in [('C',109459893),('D',109459833)]:
    for suffix,y in [('',109460111),('2',109460117),('_042',109460042),('_045',109460045)]:
        row,=loc.index[(loc.chromosome=='chr12')&(loc.strand=='+')&(loc.start==x)&(loc.end==y)]
        mapping[row+1]=donor+suffix
counts={route:np.zeros(len(runs),dtype=int) for route in mapping.values()}
with gzip.open(files['MM'],'rt') as f:
    line=next(line for line in f if not line.startswith('%'))
    nr,nc,entries=map(int,line.split())
    assert (nr,nc)==(len(loc),len(runs))
    seen=0
    for block in pd.read_csv(f,sep=r'\s+',names=['row','col','reads'],chunksize=500000):
        seen+=len(block)
        for r in block[block.row.isin(mapping)].itertuples():
            counts[mapping[r.row]][r.col-1]+=r.reads
    assert seen==entries
for route,a in counts.items():runs[route]=a
runs.to_csv(root/'fetal_sorted_liver_counts.tsv',sep='\t',index=False)
print(runs.groupby('platform')[['C','C2','D','D2']].agg(['size','sum']).to_string())
print(runs[runs.title.str.contains('#',regex=False)][['title','cell marker','C','C2','D','D2']].to_string(index=False))
