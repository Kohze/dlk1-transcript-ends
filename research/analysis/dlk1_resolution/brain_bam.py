from pathlib import Path
import re, json, pandas as pd,numpy as np,sys,hashlib
o=Path(__file__).resolve().parent
ac=o.parent/'inputs_raw'
v=o.parent/'dlk1_print2'
b=v.parent/'dlk1_extensions';a=v.parent/'dlk1_computational_audit'
d=o.parent/'inputs_local'
A=d/'Dlk1_donor_preference_print';B=d/'DLK1_peptide_coverage_print'
def save(t,name):t.to_csv(o/(name+'.tsv'),sep='\t',index=False)
s=d/'Dlk1_print/source_data'
f=d/'Dlk1_donor_acceptor_print/source_data'
e=d/'Dlk1_adipogenesis/source_data'
l=d/'Dlk1_distal_RNA/source_data'
sys.path.insert(0,str(ac/'modules'))
import bamnostic,struct,gzip
from collections import Counter
import concurrent.futures as cf
base=ac/'GSE246857'
def extract(file):
 parent='maternal' if 'maternal' in file.name else 'paternal'
 with bamnostic.AlignmentFile(str(file),'rb') as h:
  names=list(h.references); idx=names.index('chr12')
  assert h.lengths[names.index('chr1')]==195471971
  print(parent,len(names),idx,flush=True)
 with gzip.open(file,'rb') as h:
  assert h.read(4)==b'BAM\x01'
  def integer():return int.from_bytes(h.read(4),'little')
  head=h.read(integer()).decode()
  assert 'SO:coordinate' in head
  (o/(parent+'_header.sam')).write_text(head,encoding='utf8')
  assert integer()==len(names)
  for nm in names:
   assert h.read(integer())[:-1].decode()==nm
   integer()
  n=0;segments=[]
  while True:
   n+=1
   size=integer()
   if not size:break
   read=h.read(size)
   assert len(read)==size
   chrom,start=struct.unpack_from('<ii',read)
   if chrom>idx or (chrom==idx and start>109470000):break
   if chrom==idx and start>=109390000:segments.append(read)
 print(parent,'through',n,len(segments),flush=True)
 rows=[]
 for record in segments:
  chrom,start,readname,mapq,bin_,cn,flag,sl=struct.unpack_from('<iiBBHHHi',record)
  i=32+readname
  name=record[32:i-1].decode()
  cg=struct.unpack_from('<'+'I'*cn,record,i);i+=cn*4
  cig=''.join(str(k>>4)+'MIDNSHP=X'[k&15]for k in cg)
  end=start+sum(k>>4 for k in cg if k&15 in (0,2,3,7,8))
  seq=''.join('=ACMGRSVTWYHKDBN'[ch] for byte in record[i:i+(sl+1)//2]for ch in [byte>>4,byte&15])[:sl]
  rows.append([parent,name,start,end,cig,flag,mapq,seq])
 t=pd.DataFrame(rows,columns='parent read start end cigar flag mapq seq'.split())
 save(t,'brain_'+parent)
 return t
if __name__=='__main__':
 pats=list(base.glob('*.bam'));assert len(pats)==2
 with cf.ThreadPoolExecutor(2) as pool:w=pd.concat(pool.map(extract,pats),ignore_index=True)
 save(w,'brain')
 print(w.groupby('parent').size())
 print(w[(w.start<109464000)&(w.end>=109453000)][['parent','start','end','cigar']].head().to_string(index=False))

