"""Compare the neural postnatal shift with length-matched annotated terminal exons."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import gzip,re
import numpy as np
import pandas as pd
import fsspec,pybigtools
from fetal_terminal_external import HERE,BASE

def select():
    genes=defaultdict(list);terminal={};ident={}
    with gzip.open(HERE.parent/'heart_reference/gencode.vM21.primary_assembly.annotation.gtf.gz','rt') as stream:
        for line in stream:
            if line.startswith('#'):continue
            ch,_,kind,left,right,_,strand,_,att=line.rstrip().split('\t')
            if kind not in ['gene','exon'] or not re.fullmatch(r'chr\d+',ch):continue
            left,right=int(left)-1,int(right)
            gene=re.search('gene_id "([^"]+)',att)[1]
            if kind=='gene':genes[ch].append((left,right,gene));continue
            if 'transcript_type "protein_coding"' not in att:continue
            tx=re.search('transcript_id "([^"]+)',att)[1]
            ident[gene]=re.search('gene_name "([^"]+)',att)[1]
            key=(gene,tx);prev=terminal.get(key)
            if prev is None or (strand=='+' and right>prev[2]) or (strand=='-' and left<prev[1]):terminal[key]=(ch,left,right,strand)
    options=defaultdict(set)
    for (g,_),ex in terminal.items():options[g].add(ex)
    rows=[]
    for gene,ex in options.items():
        if len(ex)!=1 or ident[gene]=='Dlk1':continue
        ch,a,b,st=next(iter(ex))
        if not 3450<=b-a<=4000:continue
        if any(other!=gene and x<b and y>a for x,y,other in genes[ch]):continue
        rows.append(dict(gene=ident[gene],gene_id=gene,chrom=ch,start=a,end=b,strand=st,length=b-a))
    panel=pd.DataFrame(rows).assign(distance=lambda v:(v.length-3730).abs()).sort_values(['distance','gene_id']).head(24)
    assert len(panel)==24
    return panel

def run():
    panel=select()
    panel.to_csv(HERE/'fetal_terminal_bias_panel.tsv',sep='\t',index=False)
    m=pd.read_table(HERE/'fetal_terminal_external_samples.tsv').query("tissue in ['forebrain','hindbrain'] and phase=='postnatal'")
    def one(r):
        url=f'{BASE}/{r.external_id[-2:]}/sra.base_sums.ERP108893_{r.external_id}.ALL.bw'
        rows=[]
        with fsspec.open(url,'rb',block_size=32768,cache_type='blockcache').open() as stream, pybigtools.open(stream) as w:
            for g in panel.itertuples():
                v=np.asarray(w.values(g.chrom,g.start,g.end,fillna=0))
                x=(v if g.strand=='+' else v[::-1])[-3219:]
                prox=x[:264].mean();dist=x[600:].mean()
                rows.append(dict(gene=g.gene,external_id=r.external_id,tissue=r.tissue,age=r.age,proximal=prox,distal=dist,ratio=dist/prox if prox>0 else np.nan))
        return rows
    with ThreadPoolExecutor(12) as pool:d=pd.DataFrame([row for result in pool.map(one,m.itertuples()) for row in result])
    d.to_csv(HERE/'fetal_terminal_bias_profile.tsv',sep='\t',index=False)
    a=pd.concat([d,m.assign(gene='Dlk1')],ignore_index=True)
    b=a[a.age.isin(['P0','P14'])].copy()
    keep=b.groupby(['gene','tissue']).proximal.min().ge(5).rename('keep')
    b=b.join(keep,on=['gene','tissue']).query('keep')
    q=b.groupby(['gene','tissue','age']).ratio.median().unstack()
    q['fold']=q.P14/q.P0;q.to_csv(HERE/'fetal_terminal_bias_contrasts.tsv',sep='\t')
    for t,v in q.reset_index().groupby('tissue'):
        print(t,'eligible',len(v)-1,'controls',v[v.gene!='Dlk1'].fold.describe().round(2).to_dict(),'Dlk1',v[v.gene=='Dlk1'].fold.item())
if __name__=='__main__':run()
