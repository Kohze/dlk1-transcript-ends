"""Retrieve two independent nuclear exon controls from the E14.5 fetal liver BAMs."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import gzip
import pandas as pd
from fetal_paired_fetch import HERE,RemoteBam,bounded_slice

CONTROLS={'Actb':('chr5',142903114,142903941),'Pabpc1':('chr15',36608313,36608973)}

def retrieve(task):
    lib,(gene,(chrom,start,end))=task
    f=HERE/'fetal_paired_control_slices'/(lib.bam+'_'+gene+'.bam.gz')
    if f.exists():return
    remote=RemoteBam(lib.url,lib.bytes)
    try:blob=bounded_slice(remote,chrom,start-100,end+100)
    finally:remote.session.close()
    temp=f.with_suffix('.partial')
    temp.write_bytes(gzip.compress(blob,mtime=0));temp.replace(f)
    print(f.name,len(blob),flush=True)

if __name__=='__main__':
    data=pd.read_table(HERE/'fetal_paired_manifest.tsv')
    libs=data[(data.tissue=='liver')&(data.age==14.5)]
    (HERE/'fetal_paired_control_slices').mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(retrieve,product(libs.itertuples(),CONTROLS.items())))
