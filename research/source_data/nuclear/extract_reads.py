from init import *
from isal import igzip
from ahocorasick_rs import BytesAhoCorasick
from collections import Counter
import gzip
sys.path.insert(0,str(s))
from fetal_clone_audit import ref,tag,edges,rc
from fetal_postnatal_linkage import inspect
seq=ref(109459606,109460655)
words={seq[i:i+17]for i in range(0,len(seq)-16,4)}
words.update([rc(w) for w in words.copy()])
match=BytesAhoCorasick(sorted(words))
z=pd.read_table(o/'nuclear_manifest.tsv')
def extract(row):
 p=ac/(row.acc+'.fastq.gz');out=ac/(row.acc+'.local.gz')
 if not p.exists() or out.exists():return
 assert hashlib.md5(p.read_bytes()).hexdigest()==row.md5
 records=0;sels=[];c=Counter()
 with igzip.open(p,'rb')as f1:
  for name in f1:
   records+=1
   dna=next(f1).strip();next(f1);qual=next(f1).strip()
   bc=name.strip().split()[0].split(b':')[-1]
   c[bc[:-11]]+=1
   if len(match.find_matches_as_indexes(dna))>=3:sels.append([name.strip().decode()[1:],dna.decode(),qual.decode(),bc.decode()])
 assert records==row.n,(row.acc,records,row.n)
 t=pd.DataFrame(sels,columns=['read','seq','qual','code'])
 t['depth']=[c[b.encode()[:-11]] for b in t.code]
 t.to_csv(out,sep='\t',index=False,compression='gzip')
 print(row.acc,records,len(c),len(sels),flush=True)
if __name__=='__main__':
 for row in z.itertuples():extract(row)

