"""Verify droplet linkage and assignment filtering against complete corrected-read files."""
import re,time
import requests
import pandas as pd
from fetal_postnatal_allinfo import CACHE,BASE,HERE
from fetal_postnatal_chains import classify
def one(sample):
    url=BASE+sample+'_corrected_reads.bed'
    path=CACHE/(sample+'.bed.part');data=CACHE/'bed_regions';data.mkdir(exist_ok=True)
    for attempt in range(20):
        off=path.stat().st_size if path.exists() else 0
        with requests.get(url,headers={'Range':f'bytes={off}-'},stream=True,timeout=120) as r:
            if r.status_code==429:
                time.sleep(max(30,int(r.headers.get('Retry-After','30'))));continue
            r.raise_for_status()
            if r.status_code==206:
                start,end,total=map(int,re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers['Content-Range']).groups())
                assert start==off and end==total-1
            else:off=0;total=int(r.headers['Content-Length'])
            with path.open('ab' if off else 'wb') as out:
                for chunk in r.iter_content(2**20):out.write(chunk)
            assert path.stat().st_size==total
            break
    else:raise IOError('Corrected BED retrieval throttled')
    n=0;rows=[]
    with path.open('rb') as f:
        for line in f:
            n+=1
            if not line.startswith(b'chr12\t'):continue
            t=line.rstrip().split(b'\t');a,b=int(t[1]),int(t[2])
            if t[5]!=b'+' or a>=109463336 or b<=109452822:continue
            ex=[(a+o,a+o+s) for o,s in zip(map(int,t[11].rstrip(b',').split(b',')),map(int,t[10].rstrip(b',').split(b',')))]
            if any(lo<109463336 and hi>109452822 for lo,hi in ex):
                rows.append(dict(sample=sample,read=t[3].decode(),start=a,end=b,route=classify(ex)['route'],exons=','.join(f'{lo}-{hi}' for lo,hi in ex)))
    records=pd.DataFrame(rows)
    records.to_csv(data/(sample+'.tsv'),sep='\t',index=False)
    pd.DataFrame([dict(sample=sample,source=url,source_bytes=total,file_records=n,overlapping=len(rows),method='full scan')]).to_csv(data/(sample+'.meta.tsv'),sep='\t',index=False)
    path.unlink()
    print(sample,n,len(records),flush=True)
if __name__=='__main__':
    samples=['P21_SC_M1_HIPP','P14_SC_M5_VIS']
    for sample in samples:
        path=CACHE/'bed_regions'/(sample+'.meta.tsv')
        if not path.exists() or 'file_records' not in pd.read_table(path):one(sample)
    for suffix,target in [('.tsv','check'),('.meta.tsv','bracket')]:
        pd.concat([pd.read_table(CACHE/'bed_regions'/(s+suffix)) for s in samples]).to_csv(HERE/f'fetal_postnatal_bed_{target}.tsv',sep='\t',index=False)
