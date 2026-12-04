"""Retrieve the paired-end fetal Dlk1 region from eight released mm10 M21 BAMs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip,sys
import requests
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from wgbs_fragments import RemoteBam

def bounded_slice(remote, chrom="chr12", start=109458700, end=109464340):
    target=next(i for i,(name,_) in enumerate(remote.refs) if name==chrom)
    def bracket(position):
        lo=0;hi=remote.size
        while hi-lo>600000:
            mid=(lo+hi)//2
            offset,data=remote.blocks(mid,min(mid+131072,remote.size))
            _,coord=remote.first_record(data)
            if coord<(target,position):lo=offset
            else:hi=offset
        return lo,hi
    lo,_=bracket(start);_,hi=bracket(end)
    _,data=remote.blocks(lo-262144,hi+262144)
    p,first=remote.first_record(data)
    assert first<(target,start)
    records=[]
    while (entry:=remote.record(data,p)) is not None:
        nxt,coord=entry
        if coord>(target,end):return remote.header+b''.join(records)
        if coord>=(target,start):records.append(data[p:nxt])
        p=nxt
    raise ValueError('Missing end bracket')
    
def retrieve(row):
    dest=HERE/'fetal_paired_slices'/(row['bam']+'.bam.gz')
    if dest.exists():return
    remote=RemoteBam(row['url'],row['bytes'])
    try: blob=bounded_slice(remote)
    finally: remote.session.close()
    temp=dest.with_suffix('.partial')
    temp.write_bytes(gzip.compress(blob,mtime=0))
    temp.replace(dest)
    print(row['bam'],len(blob),flush=True)

if __name__=='__main__':
    rows=[]
    for acc,tissue,age in [('ENCSR000BZH','liver',14),('ENCSR000BZI','liver',14.5),('ENCSR000BZO','liver',18),('ENCSR000BZJ','whole brain',14.5)]:
        response=requests.get(f'https://www.encodeproject.org/experiments/{acc}/',params={'format':'json'},timeout=40)
        response.raise_for_status()
        files=[f for f in response.json()['files'] if f['output_type']=='alignments' and f.get('assembly')=='mm10' and f.get('genome_annotation')=='M21' and f['status']=='released']
        assert len(files)==2 and len({tuple(f['biological_replicates']) for f in files})==2
        for f in files:
            rows.append(dict(experiment=acc,tissue=tissue,age=age,replicate=f['biological_replicates'][0],bam=f['accession'],url=f['cloud_metadata']['url'],bytes=f['file_size'],md5=f['md5sum']))
    pd.DataFrame(rows).to_csv(HERE/'fetal_paired_manifest.tsv',sep='\t',index=False)
    (HERE/'fetal_paired_slices').mkdir(exist_ok=True)
    with ThreadPoolExecutor(5) as pool:list(pool.map(retrieve,rows))
