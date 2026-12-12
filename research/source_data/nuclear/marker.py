from extract_reads import *
import pickle
from collections import defaultdict
groups={'cortex':'Star Cyp11a1 Cyp11b1 Cyp11b2 Cyp21a1 Mc2r Hsd3b1 Hsd3b6 Fdx1 Akr1b7 Cyp11b3 Nr5a1 Scarb1 Mrap','medulla':'Th Dbh Chga Chgb Pnmt Scg2 Scg3 Ddc Phox2b Slc18a1 Slc18a2 Npy','vascular':'Pecam1 Cdh5 Emcn Vwf Kdr Esam Plvap','stromal':'Dcn Col1a1 Col3a1 Pdgfra Col1a2 Lum','immune':'Ptprc Lyz2 C1qa C1qb Adgre1 Cd74 Tyrobp Cd68','glia':'Sox10 Plp1 S100b Mpz'}
def gen():
 p=base/'analysis_cache/GSE154572_day0/gencode.vM21.transcripts.fa.gz'
 with igzip.open(p,'rb')as ff:
  w=[];g=None
  for x in ff:
   if x.startswith(b'>'):
    if w:yield g,b''.join(w)
    w=[];g=x.split(b'|')[5].decode()
   else:w.append(x.strip())
  if w:yield g,b''.join(w)
def index1():
 if (o/'nuclear_markers.tsv').exists():return {w.encode():g for w,g in pd.read_table(o/'nuclear_markers.tsv',usecols=['word','gene']).values}
 file=ac/'marker.pkl'
 if file.exists():return pickle.loads(file.read_bytes())
 selected={g:name for name,q in groups.items()for g in q.split()}
 w=defaultdict(set)
 for g,x in gen():
  if g in selected:
   for j in range(0,len(x)-30,5):
    u=x[j:j+31]
    if len(set(u))==4 and max(Counter(u).values())<18:w[u].add(g);w[rc(u)].add(g)
 keys=sorted(w);mm=BytesAhoCorasick(keys)
 for g,x in gen():
  for i,_,_ in mm.find_matches_as_indexes(x,overlapping=True):w[keys[i]].add(g)
 lib={k:next(iter(v))for k,v in w.items()if len(v)==1}
 print(len(lib),set(selected)-set(lib.values()),flush=True)
 file.write_bytes(pickle.dumps(lib));save(pd.DataFrame([[k.decode(),g,selected[g]]for k,g in lib.items()],columns=['word','gene','class']),'nuclear_markers')
 return lib
if __name__=='__main__':
 lib=index1();keys=sorted(lib);matcher=BytesAhoCorasick(keys)
 for row in z.itertuples():
  path=ac/(row.acc+'.local.gz');out=ac/(row.acc+'.marks.tsv')
  if not path.exists() or out.exists():continue
  t=pd.read_table(path,keep_default_na=False)
  if not len(t):continue
  cells=set(t.code.str[:-11]);stats=defaultdict(Counter);n=Counter();seen=defaultdict(set)
  with igzip.open(ac/(row.acc+'.fastq.gz'),'rb')as h:
   for ln in h:
    seq1=next(h).strip();next(h);next(h)
    code=ln.strip().split()[0].split(b':')[-1].decode();cell=code[:-11]
    if cell not in cells:continue
    n[cell]+=1;seen[cell].add(code)
    counts=Counter(lib[keys[k]]for k,i,j in matcher.find_matches_as_indexes(seq1))
    for g,v1 in counts.items():
     if v1>=2:stats[cell][g,code]=max(v1,stats[cell][g,code])
  x=pd.DataFrame([[cell,n[cell],len(seen[cell]),g,k[-10:],value] for cell in cells for (g,k),value in (stats[cell] or {('none','none'):0}).items()],columns='cell depth umi_count gene umi words'.split())
  x.to_csv(out,sep='\t',index=False)
  print(row.acc,len(x),flush=True)

