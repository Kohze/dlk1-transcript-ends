"""Recover spliced P7 Dlk1 read chains from the four author-supplied mm10 GFFs."""
import gzip,re
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import pandas as pd
import requests
from fetal_postnatal_linkage import HERE,J
def main():
    def get(gsm):
        r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params=dict(acc=gsm,targ='self',form='text',view='full'),timeout=30)
        r.raise_for_status();assert 'Genome_build: mm10' in r.text
        url=re.search(r'ftp://[^\s]+\.gff\.gz',r.text)[0].replace('ftp:','https:')
        sample=re.search(r'!Sample_title = ([^\r\n]+)',r.text)[1]
        pattern=re.compile(rb'(?:^|\n)(chr12\t[^\n]*?\tcDNA_match\t1094[56]\d{4}\t[^\n]+)')
        reads=defaultdict(set);n=0
        with requests.get(url,stream=True,timeout=90) as res:
            res.raise_for_status()
            with gzip.GzipFile(fileobj=res.raw) as f:
                tail=b''
                while chunk:=f.read(4*1024**2):
                    body,tail=(tail+chunk).rsplit(b'\n',1);n+=1+body.count(b'\n')
                    for m in pattern.finditer(body):
                        ch,src,kind,a,b,_,st,_,att=m[1].decode().split('\t',8)
                        a,b=int(a)-1,int(b)
                        if st=='+' and a>=109452700 and b<=109463800:
                            name=re.search(r'read_id\s+"([^"]+)',att)[1]
                            reads[name].add((a,b))
                assert not tail
        out=[]
        for name,ex in reads.items():
            ex=sorted(ex);js={(x[1],y[0]) for x,y in zip(ex,ex[1:])}
            call=[k for k,v in J.items() if v in js]
            if any(a<=109459875 and b>=109460135 for a,b in ex):call.append('A')
            out.append(dict(gsm=gsm,sample=sample,read=name,route=call[0] if len(call)==1 else 'unknown',end=ex[-1][1],exons=','.join(f'{a}-{b}' for a,b in ex)))
        print(sample,len(out),flush=True)
        return out,dict(gsm=gsm,sample=sample,url=url,lines=n,overlap_reads=len(out))
    with ThreadPoolExecutor(4) as pool:sets=list(pool.map(get,[f'GSM{x}' for x in range(4800804,4800808)]))
    pd.DataFrame([row for rows,_ in sets for row in rows],columns=['gsm','sample','read','route','end','exons']).to_csv(HERE/'fetal_postnatal_p7_reads.tsv',sep='\t',index=False)
    pd.DataFrame([m for _,m in sets]).to_csv(HERE/'fetal_postnatal_p7_manifest.tsv',sep='\t',index=False)
if __name__=='__main__':main()
