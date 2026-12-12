from extract_reads import *
from marker import groups
g=pd.read_table(o/'nuclei_exact.tsv',keep_default_na=False)
h=g[g.snps.isin(['CT','TC'])&g.outer_agrees &g.upstream_spliced &g.route.eq(g.route24)&g.route.isin(['A','B','B150','C','C2','D','D2'])].copy()
assert len(h)==6
# Require concordance with 12 nt flanks, assess marker tag positions and quality, separate tail rule from mapped-end support.
obs=[];marker=[]
for u in h.itertuples():
 m=pd.read_table(ac/(u.file+'.marks.tsv'))
 t=m[m.cell.eq(u.cell)];marker.append(t.assign(file=u.file))
 tags={k:int(t.gene.isin(v1.split()).sum())for k,v1 in groups.items()}
 genes={k:t.loc[t.gene.isin(v1.split()),'gene'].nunique()for k,v1 in groups.items()}
 seq2=pd.read_table(ac/(u.file+'.local.gz'),keep_default_na=False)
 rr=seq2[seq2.read.eq(u.read)].iloc[0];w=rr.seq.encode()
 qual=[];a12=[]
 for i,snp in zip([109459744,109460326],u.snps):
  k=ref(i-8,i)+snp.encode()+ref(i+1,i+9);assert w.count(k)==1
  qual.append(ord(rr.qual[w.index(k)+8])-33)
  a12.append((ref(i-12,i)+snp.encode()+ref(i+1,i+13)) in w)
 suffix=u.unaligned;gap=int(bool(suffix) and not suffix.startswith('A'))
 aa=len(suffix[gap:])-len(suffix[gap:].lstrip('A'))
 # require compact terminal departure from local genomic sequence. Downstream A counts assess internal priming.
 site=u.end0+gap
 as20=ref(u.end0,u.end0+20).count(b'A')
 tail_ok=(aa>=10 and gap<=1 and as20<12 and b'AAAAAA' not in ref(u.end0,u.end0+20))
 onegroup=genes['medulla']>=3 and sum(tags.values())==tags['medulla']
 obs.append(dict(file=u.file,spec=u.spec,read=u.read,cell=u.cell,umi=u.umi,depth=u.depth,platform=u.platform,route=u.route,snps=u.snps,Q1=qual[0],Q2=qual[1],flank12=all(a12),end0=u.end0,offset=gap,runA=aa,A20=as20,tail_ok=tail_ok,short=109460570<=u.end0<=109460680,medulla_only=onegroup,medulla_genes=genes['medulla'],**tags,**{'sequence':rr.seq,'quality':rr.qual}))
save(pd.concat(marker),'marker_hits')
u=pd.DataFrame(obs);bam=pd.read_table(o/'nuclear_alignment.tsv').set_index('read')
for rr in u.itertuples():
 b1=bam.loc[rr.read.split(':')[0]]
 assert b1.chrom=='chr12' and b1.mapq==60 and rr.end0==b1.end0
 assert '1391N' in b1.cigar and dict(A='1391N10',B150='150N',C2='225N',D2='285N')[rr.route]in b1.cigar
save(u,'joint');print(u.drop(columns=['sequence','quality','umi','read','cell']).to_string(index=False))
print('files',len(list(ac.glob('*.local.gz'))),'screen',sum(len(pd.read_table(path))for path in ac.glob('*.local.gz')),len(g))
print('multiple',g.groupby(['file','cell','umi']).size().max(),h.groupby(['file','cell']).size().max())

