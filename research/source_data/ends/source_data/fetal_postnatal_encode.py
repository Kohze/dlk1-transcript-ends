"""Audit exact Dlk1 splice tags and terminal extent in original ENCODE neural cDNAs."""
import gzip,hashlib,re,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from ahocorasick_rs import BytesAhoCorasick
from isal import igzip
import requests
import pandas as pd
from fetal_clone_audit import ref,tag,edges,rc
HERE=Path(__file__).resolve().parent
CACHE=HERE.parent/'dlk1_neural_fastq'
ACCESSIONS=['ENCSR735DVG','ENCSR778WIC','ENCSR038FOD','ENCSR026WRM','ENCSR146ZFC','ENCSR791JQO','ENCSR631KNS','ENCSR862DMK','ENCSR861RCH','ENCSR972DID','ENCSR909NPF']
def manifest():
    rows=[]
    for accession in ACCESSIONS:
        res=requests.get('https://www.encodeproject.org/experiments/'+accession+'/',params={'format':'json'},timeout=30);res.raise_for_status()
        d=res.json()
        bios={r['biological_replicate_number']:r['library']['biosample'] for r in d['replicates']}
        for f in d['files']:
            if (f['status'],f['file_format'],f['output_type'])!=('released','fastq','reads'):continue
            i,=f['biological_replicates'];b=bios[i]
            rows.append(dict(experiment=accession,file=f['accession'],biosample=b['accession'],summary=b['summary'],tissue=d['biosample_ontology']['term_name'],platform=f.get('platform',{}).get('term_name','') if isinstance(f.get('platform'),dict) else f.get('platform',''),url=f['cloud_metadata']['url'],md5=f['md5sum'],size=f['file_size'],records=f.get('read_count')))
    return pd.DataFrame(rows)
def main():
    CACHE.mkdir(exist_ok=True)
    file=HERE/'fetal_postnatal_encode_manifest.tsv'
    m=pd.read_table(file) if file.exists() else manifest()
    m.to_csv(file,sep='\t',index=False)
    anchors=[tag(v,12) for v in edges.values()]+[ref(a,a+24) for a in [109459796,109459930,109460161,109460485,109461280,109462004,109463198]]
    pattern=BytesAhoCorasick(anchors+[rc(a) for a in anchors])
    def extract(r):
        out=CACHE/(r.file+'.tsv.gz')
        if out.exists():return pd.read_table(out)
        local=CACHE/(r.file+'.fastq.gz')
        for attempt in range(3):
            try:
                if local.is_file() and local.stat().st_size==r.size:break
                offset=local.stat().st_size if local.exists() else 0
                with requests.get(r.url,headers={'Range':f'bytes={offset}-'},stream=True,timeout=(20,90)) as res:
                    res.raise_for_status()
                    if res.status_code!=206 or res.headers.get('Content-Range')!=f'bytes {offset}-{r.size-1}/{r.size}':raise IOError('Invalid source byte range')
                    with local.open('ab') as stream:
                        for chunk in res.iter_content(2**20):stream.write(chunk)
                if local.stat().st_size!=r.size:raise IOError('Length mismatch')
                break
            except (OSError,requests.RequestException):
                if attempt==2:raise
                time.sleep(2**attempt)
        with local.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==r.md5
        hits=[];n=0
        with igzip.open(local,'rb') as f:
            while header:=f.readline():
                seq=f.readline().strip();plus=f.readline();qual=f.readline().strip();n+=1
                assert header.startswith(b'@') and plus.startswith(b'+') and len(seq)==len(qual)
                if pattern.find_matches_as_indexes(seq):hits.append((r.file,header.split()[0][1:].decode(),seq.decode()))
        if pd.notna(r.records):assert n==r.records,(n,r.records)
        ans=pd.DataFrame(hits,columns=['file','read','sequence'])
        tmp=out.with_suffix('.writing');ans.to_csv(tmp,sep='\t',index=False,compression='gzip');tmp.replace(out);local.unlink()
        print(r.file,n,len(ans),flush=True)
        return ans
    print(m[['file','summary','size']].to_string(index=False),flush=True)
    with ThreadPoolExecutor(4) as pool:z=pd.concat(pool.map(extract,m.itertuples()),ignore_index=True)
    z.to_csv(HERE/'fetal_postnatal_encode_reads.tsv.gz',sep='\t',index=False)
if __name__=='__main__':main()
