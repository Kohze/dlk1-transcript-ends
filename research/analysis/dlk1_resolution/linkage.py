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

import gzip
gen=''.join((l/'inputs/mm10_chr12_109440000_109470000.fa').read_text().splitlines()[1:]).upper()
def dna(i,j):return gen[i-440001:j-440000]
w=pd.read_table(o/'brain.tsv')
calls=[]
for r in w.itertuples():
 if r.flag & (4+256+2048):continue
 geno=r.start+1;idx=0;snv={};deln=0
 for n,op in re.findall(r'(\d+)([MIDNSHP=X])',r.cigar):
  n=int(n)
  if op in 'M=X':
   for pos in [109459745,109460327]:
    if geno<=pos<geno+n:snv[pos]=r.seq[idx+pos-geno]
  if op in 'DN':deln+=n
  if op in 'M=XDN':geno+=n
  if op in 'M=XIS':idx+=n
 assert idx==len(r.seq) and geno==r.end+1
 def word(i,j,n=12):return dna(i-n+1,i)+dna(j,j+n-1) in r.seq
 up=[word(i,j) for i,j in [(455048,455493),(455623,458074),(458215,459607)]]
 local=[word(i,i+1,24)for i in [459832,459892,460042,460045,460111,460117]]
 end=r.end-109000000;down=dna(end+1,end+20)
 calls.append([r.parent,r.read,r.mapq,r.start,r.end,len(r.seq),deln,''.join(snv.values()),sum(up),word(458215,459607,20),sum(local),down,down.count('A')])
t=pd.DataFrame(calls,columns='parent read mapq start0 end0 length gap_bases chromosome upstream12 last20 retention24 downstream A20'.split())
assert t.read.is_unique and t.shape[0]==9 and (t.chromosome=='TC').all() and (t.retention24==6).all() and (t.upstream12==3).all()
for p in (ac/'GSE246857').glob('*.count.txt.gz'):
 v1=int([x.strip().split('\t')[1] for x in gzip.open(p,'rt') if x.startswith('Dlk1\t')][0])
 assert t.parent.eq(p.name.split('_')[2]).sum()==v1
print(t.drop(columns=['read','start0','mapq']).to_string(index=False))
save(t,'brain_linkage')
g=pd.read_table(s/'fetal_postnatal_chain_audit.tsv.gz').query('source=="Assigned ONT"')
z=g.merge(pd.read_table(s/'fetal_postnatal_allinfo_reads.tsv.gz'),on=['read','sample','poly_a','umi','cluster','barcode'],validate='1:1')
assert len(z)==85
z['called']=z.route.ne('unknown')&z.upstream_spliced
z['both']=z.called & z.tss.str.startswith('chr') & z.poly_a.str.startswith('chr')
z['first']=z.both & z.tss.str.contains('chr12_109453')
save(z[['sample','read','barcode','umi','tss','route','poly_a','upstream_spliced','called','both','first']],'brain_ONT')
p=pd.read_table(s/'fetal_postnatal_cell_pairs.tsv')
for label in ['called','both','first']:
 sub=z[z[label]]; ids=set(sub.read);p[label]=p.read1.isin(ids)&p.read2.isin(ids)
 p['TSS_equal']=p.read1.map(z.set_index('read').tss)==p.read2.map(z.set_index('read').tss)
 print(label,len(sub),len(sub.drop_duplicates(['sample','barcode','umi'])),len(sub.drop_duplicates(['sample','barcode'])))
print(p[['route1','route2','same_PAS','TSS_equal','called','both','first']])
save(p,'brain_pairs')

