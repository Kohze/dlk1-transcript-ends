"""Read the independent cerebellum study's own mm9 coverage tracks (GSE23525)."""
from concurrent.futures import ThreadPoolExecutor
import gzip,re
import requests
import pandas as pd
import numpy as np
from fetal_terminal_external import HERE,START,END

def source_start():
    matches=[]
    with gzip.open(HERE.parent/'reference_tables/mm10ToMm9.over.chain.gz','rt') as stream:
        for line in stream:
            f=line.split()
            if not f:continue
            if f[0]=='chain':
                valid=f[2]==f[7]=='chr12' and f[4]==f[9]=='+'
                t,q=int(f[5]),int(f[10]);continue
            step=int(f[0])
            if valid and t<=START and END<=t+step:matches.append(q+START-t)
            if len(f)==3:t+=step+int(f[1]);q+=step+int(f[2])
    assert len(matches)==1
    return matches[0]
def main():
    first=source_start()
    def read(gsm):
        meta=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params=dict(acc=gsm,targ='self',form='text',view='full'),timeout=30)
        meta.raise_for_status()
        assert 'genome build mm9' in meta.text
        stage=re.search(r'!Sample_title = (\w+)_Cerebellum_mRNA',meta.text)[1]
        url=re.search(r'ftp://[^\s]+\.wig\.gz',meta.text)[0].replace('ftp:','https:')
        cov=np.zeros(END-START)
        active=False;seen=False
        with requests.get(url,stream=True,timeout=60) as res:
            res.raise_for_status()
            with gzip.GzipFile(fileobj=res.raw) as stream:
                for line in stream:
                    if line.startswith(b'variableStep'):
                        active=b'chrom=chr12 ' in line;span=int(re.search(rb'span=(\d+)',line)[1])
                        if seen and not active:break
                        seen|=active;continue
                    if not active:continue
                    p,v=line.split();p=int(p)-1
                    if p>=first+len(cov):break
                    if p+span>first:cov[max(0,p-first):min(len(cov),p+span-first)]=float(v)
        assert seen and cov.sum()>0
        def avg(a,b):return cov[a-START:b-START].mean()
        proximal,distal=avg(START,109460381),avg(START+600,END)
        return dict(gsm=gsm,stage=stage,mm9_start0=first,url=url,proximal=proximal,distal=distal,ratio=distal/proximal)
    with ThreadPoolExecutor(4) as pool:r=pd.DataFrame(pool.map(read,[f'GSM{x}' for x in range(587812,587816)]))
    r.to_csv(HERE/'fetal_terminal_cerebellar_samples.tsv',sep='\t',index=False)
    print(r[['gsm','stage','proximal','distal','ratio']].to_string(index=False))
if __name__=='__main__':main()
