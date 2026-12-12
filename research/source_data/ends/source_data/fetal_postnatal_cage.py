"""Locate FANTOM5 Dlk1 capped ends relative to cerebellar ChIP peak summits in GSE23525."""
from concurrent.futures import ThreadPoolExecutor
from bs4 import BeautifulSoup
import gzip,io,json,re
import pandas as pd
import requests
from fetal_postnatal_linkage import HERE

def mapping():
    blocks=[]
    with gzip.open(HERE.parent/'reference_tables/mm10ToMm9.over.chain.gz','rt') as stream:
        for line in stream:
            f=line.split()
            if not f:continue
            if f[0]=='chain':
                valid=f[2]==f[7]=='chr12' and f[4]==f[9]=='+'
                t,q=int(f[5]),int(f[10]);continue
            step=int(f[0])
            if valid and t<109480000 and t+step>109440000:blocks.append((t,t+step,q))
            if len(f)==3:t+=step+int(f[1]);q+=step+int(f[2])
    return blocks
def main():
    j=json.load(gzip.open(HERE/'fetal_postnatal_fantom.json.gz'))['robustPeaks']
    rows=[]
    for v in j:
        for r in BeautifulSoup(v['sourceScores'],'html.parser').select('tr'):
            fields=[c.get_text(' ',strip=True) for c in r.find_all('td',recursive=False)]
            if len(fields)==3:rows.append(dict(sample=fields[0],tpm=float(fields[1]),category=fields[2],peak=v['name'],start=v['chromStart'],end=v['chromEnd'],strand=v['strand']))
    pd.DataFrame(rows).to_csv(HERE/'fetal_postnatal_fantom_tpm.tsv.gz',sep='\t',index=False)
    blocks=mapping();sites=[(v['name'],v['thickStart']) for v in j if v['strand']=='+']
    def fetch(gsm):
        r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params=dict(acc=gsm,targ='self',form='text',view='full'),timeout=30);r.raise_for_status()
        assert 'genome build mm9' in r.text
        age,mark=re.search(r'!Sample_title = (\w+)_Cerebellum_([^_]+)_',r.text).groups()
        url=re.search(r'ftp://[^\s]+\.peak\.txt\.gz',r.text)[0].replace('ftp:','https:')
        r=requests.get(url,timeout=60);r.raise_for_status()
        peaks=pd.read_table(io.BytesIO(r.content),compression='gzip',names=['chrom','start','end'])
        x=peaks[peaks.chrom=='chr12']
        points=[]
        for name,pos in sites:
            matches=[q+pos-t for t,b,q in blocks if t<=pos<b]
            assert len(matches)==1
            q,=matches
            closest=x.loc[(x.start-q).abs().idxmin()]
            points.append(dict(gsm=gsm,stage=age,mark=mark,peak=name,mm10=pos,mm9=q,nearest_summit_mm9=closest.start,distance=abs(closest.start-q),url=url))
        return points
    with ThreadPoolExecutor(4) as pool:out=pd.DataFrame([v for rows in pool.map(fetch,[f'GSM{x}' for x in range(587796,587804)]) for v in rows])
    out.to_csv(HERE/'fetal_postnatal_cage_chip.tsv',sep='\t',index=False)
    print(out[out.peak.isin(['p1@Dlk1','p5@Dlk1','mm_109260.1','mm_109261.1'])].pivot(index=['stage','mark'],columns='peak',values='distance').to_string())
if __name__=='__main__':main()

