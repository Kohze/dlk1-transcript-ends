"""Audit four liver splice routes by original ENCODE alignments and exact 24-base junction words."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import pandas as pd
import requests

root=Path(__file__).resolve().parent
sys.path.append(str(root.parent))
from wgbs_fragments import RemoteBam

def input_file(name):
    for folder in (root,root.parent,root.parents[2]/'output/manuscripts/Dlk1/source_data'):
        if (folder/name).exists():return folder/name
    raise FileNotFoundError(name)

reference=''.join(input_file('fetal_clone_reference.fa').read_text().splitlines()[1:]).upper()
edges={(donor,end):form+suffix for donor,form in [(109459832,'D'),(109459892,'C')] for end,suffix in [(109460111,''),(109460117,'2')]}
words={route:reference[start-109452800-12:start-109452800]+reference[end-109452800:end-109452800+12] for (start,end),route in edges.items()}
assert len(set(words.values()))==4 and not any(w in reference for w in words.values())
for model in pd.read_table(input_file('dlk1_annotation.tsv')).itertuples():
    exons=[tuple(map(int,e.split('-'))) for e in model.exons1.split(',')]
    cdna=''.join(reference[a-1-109452800:b-109452800] for a,b in exons)
    for route,word in words.items():
        assert cdna.count(word)==int(model.form==route)
def get_json(path):
    r=requests.get('https://www.encodeproject.org'+path,params={'format':'json'},timeout=45)
    r.raise_for_status()
    return r.json()
def count(row):
    quant=get_json('/files/'+row.file_accession+'/')
    exp=get_json(quant['dataset']+'/')
    bam,=[v for v in exp['files'] if v['status']=='released' and v['file_format']=='bam' and v['output_type']=='alignments' and v['assembly']=='mm10' and v['biological_replicates']==quant['biological_replicates'] and any('ENCODE4' in a['title'] and 'M21' in a['title'] for a in v.get('analyses',[]))]
    url=bam['cloud_metadata']['url']
    remote=RemoteBam(url,bam['file_size'])
    try:region=remote.slice('chr12',109452800,109460700)
    finally:remote.session.close()
    with tempfile.TemporaryDirectory() as work:
        path=Path(work)/'region.bam'
        path.write_bytes(region)
        linux='/mnt/'+path.drive[0].lower()+path.as_posix()[2:]
        lines=subprocess.check_output(['wsl','-d','Ubuntu','--','samtools','view',linux],encoding='utf8')
    calls=defaultdict(lambda:defaultdict(set))
    for line in lines.splitlines():
        bits=line.split('\t')
        name,flag,ch,pos,quality,cigar=bits[:6]
        flag=int(flag)
        if ch!='chr12' or flag&0xf04 or int(quality)<30 or (flag&1 and not flag&2):continue
        pos=int(pos)-1
        ops=[(int(n),t) for n,t in re.findall(r'(\d+)([MIDNSHP=X])',cigar)]
        for idx,(n,op) in enumerate(ops):
            if op=='N' and (pos,pos+n) in edges and 0<idx<len(ops)-1:
                if all(t in 'M=X' and length>=8 for length,t in (ops[idx-1],ops[idx+1])):
                    calls['CIGAR'][name].add(edges[pos,pos+n])
            if op in 'MDN=X':pos+=n
        for route,word in words.items():
            if word in bits[9]:calls['sequence'][name].add(route)
    out=[]
    for rule in ('CIGAR','sequence','both'):
        names=set(calls['CIGAR'])|set(calls['sequence'])
        counts=dict.fromkeys(words,0)
        for name in names:
            value=calls[rule].get(name,set()) if rule!='both' else calls['CIGAR'].get(name,set()) & calls['sequence'].get(name,set())
            union=calls['CIGAR'].get(name,set())|calls['sequence'].get(name,set())
            if len(union)==1 and value:counts[next(iter(value))]+=1
        out.append(dict(sample=row.biosample,age=row.age,bam=bam['accession'],url=url,rule=rule,**counts))
    return out

if __name__=='__main__':
    samples=pd.read_table(input_file('dlk1_encode_forms.tsv'))
    samples=samples[(samples.tissue=='liver')&(samples.C_pair_depth>=20)&(samples.D_pair_depth>=20)]
    assert len(samples)==6
    with ThreadPoolExecutor(4) as pool:
        out=pd.DataFrame([row for block in pool.map(count,samples.itertuples()) for row in block])
    out['delta_pp']=100*(out.D2/(out.D2+out.D)-out.C2/(out.C2+out.C))
    out.to_csv(root/'fetal_donor_original_alignments.tsv',sep='\t',index=False)
    print(out.drop(columns='url').to_string(index=False))
