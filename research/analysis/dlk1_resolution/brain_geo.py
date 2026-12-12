from download import *
import tarfile,shutil
tag='GSE246857'
urls[tag]='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246857/suppl/GSE246857_RAW.tar'
base=ac/tag
base.mkdir(exist_ok=True)
size=2862837760
jobs=[(tag,i,min(i+CH,size)-1) for i in range(0,size,CH)]
with cf.ThreadPoolExecutor(4) as pool:
 for i,t in enumerate(pool.map(getchunk,jobs)):
  if i%40==0:print(i,len(jobs),flush=True)
arc=base/'GSE246857_RAW.tar'
with arc.open('wb') as g:
 for _,start,last in jobs:
  piece=(base/str(start)).read_bytes()
  assert len(piece)==last-start+1
  g.write(piece)
assert arc.stat().st_size==size
with tarfile.open(arc,'r') as t:
 for info in t:
  if info.isfile() and info.name.startswith('GSM7880078_brain_'):
   print(info.name,info.size,flush=True)
   with (base/Path(info.name).name).open('wb') as w:shutil.copyfileobj(t.extractfile(info),w)

