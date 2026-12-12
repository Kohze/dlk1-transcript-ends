from init import *
import struct,gzip,requests
def parse(p,names):
 with gzip.open(p,'rb')as h:
  def num():return int.from_bytes(h.read(4),'little')
  assert h.read(4)==b'BAM\x01';head=h.read(num())
  refs=[]
  for _ in range(num()):refs.append((h.read(num())[:-1].decode(),num()))
  while True:
   n=num()
   if not n:break
   rec=h.read(n)
   idx,st,n1,m,b,cn,fl,ln=struct.unpack_from('<iiBBHHHi',rec)
   r1=rec[32:32+n1-1].decode().split(':')[0]
   if r1 not in names:continue
   cig=struct.unpack_from('<'+'I'*cn,rec,32+n1)
   cg=''.join(str(i>>4)+'MIDNSHP=X'[i&15]for i in cig)
   end=st+sum(i>>4 for i in cig if i&15 in (0,2,3,7,8))
   yield [p.stem,r1,fl,m,refs[idx][0],st,end,cg]
x=pd.read_table(o/'nuclei_exact.tsv')
sel=x[x.snps.isin(['CT','TC'])&x.outer_agrees&x.upstream_spliced &x.route.eq(x.route24)&x.route.isin(['A','B','B150','C','C2','D','D2'])];rows=[]
for q in pd.read_table(o/'nuclear_manifest.tsv').itertuples():
 if q.acc not in sel.file.values:continue
 d1=json.loads((ac/(q.experiment+'.json')).read_bytes())
 for h in d1['files']:
  if h['file_format']!='bam' or str(h['biological_replicates'])!=q.rep:continue
  p=ac/(h['accession']+'.bam')
  if not p.exists():
   x1=requests.get(h['cloud_metadata']['url'],timeout=80);x1.raise_for_status()
   assert hashlib.md5(x1.content).hexdigest()==h['md5sum']
   p.write_bytes(x1.content)
  rows.extend(list(parse(p,set(t.split(':')[0] for t in sel.read))))
z=pd.DataFrame(rows,columns='bam read flag mapq chrom start0 end0 cigar'.split());save(z,'nuclear_alignment');print(z.to_string(index=False)[:1340])

