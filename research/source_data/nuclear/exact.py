from extract_reads import *
def agg():
 arr=[]
 for m in z.itertuples():
  path=ac/(m.acc+'.local.gz')
  if not path.exists():continue
  t=pd.read_table(path,keep_default_na=False)
  for a1 in t.itertuples():
   w=a1.seq.encode();c=inspect(w)
   if not c:continue
   def snp(i,bases,n=8):
    h=[x for x in bases if ref(i-n,i)+x.encode()+ref(i+1,i+1+n) in w]
    return h[0] if len(h)==1 else '?'
   arr.append(dict(file=m.acc,platform=m.summary.split()[0],spec=m.name.split('.')[0],read=a1.read,cell=a1.code[:-11],umi=a1.code[-10:],depth=a1.depth,length=len(w),snps=snp(109459744,'CT')+snp(109460326,'TC'),**c))
 g=pd.DataFrame(arr)
 print(len(g));print(g.groupby(['platform','route','snps']).size().head(24))
 print(g[(g.route!='unknown')&~g.snps.str.contains(r'\?')][['file','spec','platform','depth','length','route','snps','outer_agrees','upstream_spliced','end0','tail_As']].head(16).to_string(index=False))
 save(g,'nuclei_exact')
if __name__=='__main__':agg()
