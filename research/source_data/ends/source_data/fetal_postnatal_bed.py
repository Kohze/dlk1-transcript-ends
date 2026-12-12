"""Audit locus records in approximately coordinate-ordered deposited corrected-read BEDs."""
import re,time
import requests
import pandas as pd
from fetal_postnatal_allinfo import BASE,HERE
from fetal_postnatal_linkage import J
def one(sample,expected=()):
    url=BASE+sample+'_corrected_reads.bed'
    with requests.Session() as session:
        def chunk(lo,hi):
            for attempt in range(9):
                time.sleep(1.1)
                r=session.get(url,headers={'Range':f'bytes={lo}-{hi}'},timeout=40)
                if r.status_code==429:
                    time.sleep(max(10,int(r.headers.get('Retry-After','10'))));continue
                r.raise_for_status()
                a,b,n=map(int,re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers['Content-Range']).groups())
                assert (a,b,len(r.content))==(lo,hi,hi-lo+1)
                return r.content,n
            raise IOError('Range request repeatedly throttled')
        _,n=chunk(0,511);lo=0;hi=n
        while hi-lo>2000000:
            mid=(lo+hi)//2
            data,_=chunk(mid,mid+16383)
            row=data.splitlines()[1].split(b'\t');ch=row[0][3:];c=int(ch) if ch.isdigit() else 100
            if (c,int(row[1]))<(12,109457000):lo=mid
            else:hi=mid
        for pad in [1000000,4000000,16000000]:
            data,_=chunk(lo-pad,hi+pad)
            raw=[s.split(b'\t') for s in data.splitlines()[1:-1] if s.startswith(b'chr12\t')]
            if raw and int(raw[0][1])<108450000 and int(raw[-1][1])>110465000:break
        else:raise ValueError('Unable to bracket the gene')
    rows=[]
    for f in raw:
        a,b=int(f[1]),int(f[2])
        if (f[5]!=b'+' and f[3].decode() not in expected) or a>=109463336 or b<=109452822:continue
        sizes=list(map(int,f[10].rstrip(b',').split(b',')));offsets=list(map(int,f[11].rstrip(b',').split(b',')))
        ex=[(a+o,a+o+s) for o,s in zip(offsets,sizes)]
        if not any(s<109463336 and e>109452822 for s,e in ex):continue
        js={(v[1],w[0]) for v,w in zip(ex,ex[1:])}
        calls=[k for k,e in J.items() if e in js]
        if any(s<=109459875 and e>=109460135 for s,e in ex):calls.append('A')
        rows.append(dict(sample=sample,read=f[3].decode(),bed_strand=f[5].decode(),start=a,end=b,route=calls[0] if len(calls)==1 else 'unknown',exons=','.join(f'{s}-{e}' for s,e in ex)))
    return rows,dict(sample=sample,source=url,source_bytes=n,bracket_first=int(raw[0][1]),bracket_last=int(raw[-1][1]),overlapping=len(rows))
def main():
    from concurrent.futures import ThreadPoolExecutor
    from fetal_postnatal_allinfo import CACHE
    cache=CACHE/'bed_regions';cache.mkdir(exist_ok=True,parents=True)
    samples=[f'{age}_SC_{mouse}_{region}' for age,mice in [('P14',['M5','M6']),('P21',['M1','M5']),('P28',['M1','M2'])] for mouse in mice for region in ['HIPP','VIS']]
    samples+=[f'P56_SC_{mouse}_{region}' for region,mice in [('HIPP',['M1','M2']),('VIS',['M8','M9']),('CEREB',['M1','M2']),('STRI',['M1','M2']),('TH',['M5','M6'])] for mouse in mice]
    def load(key):
        tab=cache/(key+'.tsv');meta=cache/(key+'.meta.tsv')
        if not(tab.is_file() and meta.is_file()):
            out,summary=one(key)
            pd.DataFrame(out,columns=['sample','read','start','end','route','exons']).to_csv(tab,sep='\t',index=False)
            pd.DataFrame([summary]).to_csv(meta,sep='\t',index=False)
            print(key,len(out),flush=True)
        return pd.read_table(tab),pd.read_table(meta)
    with ThreadPoolExecutor(1) as pool:sets=list(pool.map(load,samples))
    pd.concat([d for d,_ in sets]).to_csv(HERE/'fetal_postnatal_bed_check.tsv',sep='\t',index=False)
    pd.concat([m for _,m in sets]).to_csv(HERE/'fetal_postnatal_bed_bracket.tsv',sep='\t',index=False)
if __name__=='__main__':main()

def verify_cell_barcodes():
    from fetal_postnatal_allinfo import CACHE
    for sample in ['P21_SC_M1_HIPP','P56_SC_M1_STRI']:
        d=pd.read_table(CACHE/(sample+'.tsv'))
        rows,meta=one(sample,set(d.read))
        out=d[['sample','read','barcode','umi']].merge(pd.DataFrame(rows),on=['sample','read'],how='left')
        out.to_csv(HERE/('fetal_postnatal_barcode_bed_'+sample+'.tsv'),sep='\t',index=False)
