"""Read the independent adult Bambu gene models and their abundances in GSE246705."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import io,gzip,re
import pandas as pd
import requests
from fetal_postnatal_linkage import HERE
ID='ENSMUSG00000040856'
BASE='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246705/suppl/GSE246705_'
def get(s):
    r=requests.get(BASE+s,timeout=120);r.raise_for_status();return r.content
def main():
    with ThreadPoolExecutor(3) as pool:
        gtf,raw=pool.map(get,['extended_annotations.gtf.gz','counts_transcript.txt.gz'])
    matrix=pd.read_table(io.BytesIO(raw),compression='gzip')
    x=matrix[matrix.GENEID.str.split('.').str[0]==ID].copy()
    ex=defaultdict(list)
    for line in gzip.GzipFile(fileobj=io.BytesIO(gtf)):
        if ID.encode() not in line or b'\texon\t' not in line:continue
        ch,_,_,a,b,_,st,_,att=line.decode().split('\t');assert ch=='chr12' and st=='+'
        tx=re.search(r'transcript_id "([^"]+)',att)[1]
        ex[tx].append((int(a)-1,int(b)))
    exons=[]
    for tx in x.TXNAME:
        chain=sorted(ex[tx]);assert chain
        exons.append(dict(transcript=tx,start=chain[0][0],end=chain[-1][1],exons=','.join(f'{a}-{b}' for a,b in chain)))
    pd.DataFrame(exons).to_csv(HERE/'fetal_postnatal_bambu_models.tsv',sep='\t',index=False)
    m=pd.read_table(HERE.parent/'granule_adult_long_read_samples.tsv')
    cols=[s+'_R1.sorted' for s in m.sample_id]
    y=x.melt(id_vars=['TXNAME','GENEID'],value_vars=cols,var_name='library',value_name='assigned')
    y['sample_id']=y.library.str.removesuffix('_R1.sorted')
    y=y.merge(m[['sample_id','tissue','mouse_id','sex','gsm']],on='sample_id',validate='many_to_one')
    y.to_csv(HERE/'fetal_postnatal_bambu_counts.tsv',sep='\t',index=False)
    print(y.groupby(['TXNAME','tissue']).assigned.sum().unstack().round(1))
    print(pd.DataFrame(exons)[['transcript','start','end']].to_string(index=False))
if __name__=='__main__':main()
