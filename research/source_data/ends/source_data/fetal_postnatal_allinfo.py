"""Extract all Dlk1-assigned reads from deposited ScISOr-Seq2 AllInfo archives."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip,re,tarfile,time
import pandas as pd
import requests
HERE=Path(__file__).resolve().parent
CACHE=HERE.parent/'dlk1_postnatal_allinfo'
BASE='https://data.nemoarchive.org/biccn/grant/rf1_tilgner/tilgner/transcriptome/scell/oxford_nanopore/mouse/processed/other/'
COLS=['read','gene','cluster','barcode','umi','introns','tss','poly_a','exons']
GENE=b'\tENSMUSG00000040856.'
def extract(name):
    key=name.split('_AllInfo')[0]
    target=CACHE/(key+'.tsv')
    if target.is_file():return pd.read_table(target)
    url=BASE+name
    partial=CACHE/(key+'.partial')
    for attempt in range(7):
        try:
            offset=partial.stat().st_size if partial.exists() else 0
            with requests.get(url,headers={'Range':f'bytes={offset}-'},stream=True,timeout=(30,120)) as res:
                res.raise_for_status()
                if res.status_code==206:
                    start,end,size=map(int,re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',res.headers['Content-Range']).groups())
                    assert start==offset and end==size-1
                else:
                    offset=0;size=int(res.headers['Content-Length'])
                with partial.open('ab' if offset else 'wb') as out:
                    for part in res.iter_content(2**20):out.write(part)
            if partial.stat().st_size!=size:raise IOError('Incomplete archive')
            break
        except (requests.RequestException,OSError) as exc:
            if attempt==6:raise
            time.sleep(min(35,3*2**attempt))
    rows=[];lines=0
    with tarfile.open(partial,'r:') as src:
        members=[m for m in src if m.isfile()]
        assert len(members)==1 and members[0].name.endswith(name[:-4]+'.gz')
        with gzip.GzipFile(fileobj=src.extractfile(members[0])) as f:
            tail=b''
            while chunk:=f.read(4*1024**2):
                body,tail=(tail+chunk).rsplit(b'\n',1)
                lines+=body.count(b'\n')+1
                for m in re.finditer(re.escape(GENE),body):
                    lo=body.rfind(b'\n',0,m.start())+1;hi=body.find(b'\n',m.end())
                    rows.append(body[lo:hi if hi>=0 else None].decode().split('\t'))
            if tail:
                lines+=1
                if GENE in tail:rows.append(tail.decode().split('\t'))
    frame=pd.DataFrame(rows,columns=COLS)
    assert frame.read.is_unique
    frame['sample']=key
    pd.DataFrame([dict(sample=key,url=url,archive_bytes=size,read_records=lines,dlk1_reads=len(frame))]).to_csv(CACHE/(key+'.manifest.tsv'),sep='\t',index=False)
    tmp=target.with_suffix('.writing');frame.to_csv(tmp,sep='\t',index=False);tmp.replace(target)
    partial.unlink()
    print(key,lines,len(frame),flush=True)
    return frame
def main():
    CACHE.mkdir(exist_ok=True)
    res=requests.get(BASE,timeout=30);res.raise_for_status()
    names=sorted(set(re.findall(r'href="([^"/]+_AllInfo\.tsv\.tar)"',res.text)))
    assert len(names)==22
    with ThreadPoolExecutor(3) as pool:d=pd.concat(pool.map(extract,names),ignore_index=True)
    d.to_csv(HERE/'fetal_postnatal_allinfo_reads.tsv.gz',sep='\t',index=False)
    pd.concat([pd.read_table(f) for f in sorted(CACHE.glob('*.manifest.tsv'))]).to_csv(HERE/'fetal_postnatal_allinfo_manifest.tsv',sep='\t',index=False)
if __name__=='__main__':main()
