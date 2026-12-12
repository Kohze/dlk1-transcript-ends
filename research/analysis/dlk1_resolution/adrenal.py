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
from itertools import combinations,product
q=pd.read_table(s/'fetal_adrenal_raw_ends.tsv.gz').merge(pd.read_table(s/'dlk1_adrenal_pacbio_manifest.tsv')[['accession','summary']],left_on='file',right_on='accession',validate='m:1')
q=q[q.upstream_spliced].copy()
q['adult']=q.summary.str.contains('adult')
q['male']=q.summary.str.contains(' male ')
q['hap']=(q.cpg_allele+q.distal_allele).map({'CT':'B6','TC':'CAST'}).fillna('unphased')
q['ab']=q.archived_route.isin(['A','B'])
six=['A','B','C','C2','D','D2']
assert len(q)==3381 and q.read.is_unique
frames={'all':q,'six':q[q.archived_route.isin(six)],'seven':q[q.archived_route.isin(six+['B150'])],'strict':q[q.archived_route.isin(six)&q.outer_agrees&q.route24.eq(q.archived_route)],'short':q[q.archived_route.isin(six)&q.end0.between(109460570,109460680)]}
def decomposition(t):
 out=[]
 for (adult,male,file),x in t.groupby(['adult','male','file']):
  n=len(x);z=x[x.hap!='unphased'];u=z.hap.eq('B6')
  out.append([file,adult,male,n,len(z),sum(u),u.mean(),sum(u)/n,(sum(u)+n-len(z))/n,z.ab.mean(),z[u].ab.mean(),z[~u].ab.mean(),z[u].ab.sum()/len(z),z[~u].ab.sum()/len(z)])
 return pd.DataFrame(out,columns='file adult male n phased B6 weight lower upper fraction B6_rate CAST_rate B6_share CAST_share'.split())
def parts(x,ad):
 y=x.groupby(ad)[['weight','fraction','B6_share','CAST_share']].mean()
 r=y.weight.values;j=y.fraction.values
 u=y.B6_share.values/r;w=y.CAST_share.values/(1-r)
 shift=(r[1]-r[0])*(u.mean()-w.mean())
 within_b=r.mean()*(u[1]-u[0]);within_c=(1-r.mean())*(w[1]-w[0])
 assert np.isclose(shift+within_b+within_c,j[1]-j[0])
 return np.array([*r,r[1]-r[0],*j,j[1]-j[0],shift,within_b,within_c])*100
summ=[];subs=[]
for lab,t in frames.items():
 x=decomposition(t);y=x.groupby('adult').mean(numeric_only=True)
 subs.append(x.assign(rule=lab))
 vals=parts(x,x.adult)
 null=[]
 for g in product(*[list(combinations(i.index,2))for _,i in x.groupby('male')]):
  null.append(parts(x,x.index.isin(g[0]+g[1])))
 p=(abs(np.array(null))>=abs(vals)-1e-8).mean(0)
 summ.append([lab,*vals,(y.lower[True]-y.upper[False])*100,(y.upper[True]-y.lower[False])*100,p[2],p[5],p[6],p[8]])
 if lab in ['all','six']:
  print(lab,x[['file','adult','male','n','phased','B6','weight','fraction']].round(4).to_string(index=False))
  print('omit',np.array([parts(z,z.adult)for i in x.index for z in [x.drop(index=i)]])[:,[2,5,6,8]].round(2))
res=pd.DataFrame(summ,columns='rule B6_4 B6_2 deltaB6 AB4 AB2 change mix withinB6 withinCAST deltaB6low deltaB6high pB6 pAB pMix pCASTcomponent'.split())
print(res.round(3).to_string(index=False))
save(res,'adrenal_summary');save(pd.concat(subs),'adrenal_samples')
t=frames['strict'].copy();t['endpoint']=np.select([t.end0.between(109460570,109460680),t.end0.between(109463274,109463394)],['proximal','distal'],'other')
save(t.groupby(['file','adult','male','hap','archived_route','endpoint']).size().reset_index(name='n'),'adrenal_linkage')
print(pd.crosstab(t.hap,t.endpoint))
print(pd.crosstab(t.hap,t.archived_route))

bounds=[]
for label,t in frames.items():
 if label=='all':continue
 data=[]
 for adult,x in t.groupby('adult'):
  # first pick one specimen uniformly in the age group, then one read uniformly within the specimen
  wt=1/x.groupby('file').read.transform('size')/x.file.nunique()
  def n(h,k):return wt[(x.hap==h)&(x.ab==k)].sum()
  a1,b1=n('B6',True),n('B6',False)
  c1,d1=n('CAST',True),n('CAST',False)
  p1,q1=n('unphased',True),n('unphased',False)
  assert abs(a1+b1+c1+d1+p1+q1-1)<1e-8
  data.append(dict(w=(a1+b1,a1+b1+p1+q1),B=(a1/(a1+b1+q1),(a1+p1)/(a1+b1+p1)),C=(c1/(c1+d1+q1),(c1+p1)/(c1+d1+p1)),ab=a1+c1+p1))
 p4,ad=data
 dw=[ad['w'][0]-p4['w'][1],ad['w'][1]-p4['w'][0]]
 gap=[np.mean([k['B'][i]-k['C'][1-i] for k in data]) for i in [0,1]]
 mixbounds=[a*b for a,b in product(dw,gap)]
 change=ad['ab']-p4['ab']
 dc=[ad['C'][i]-p4['C'][1-i] for i in [0,1]]
 bounds.append([label,len(t),sum(t.hap=='unphased'),*[r*100 for r in [change,*dw,*gap,min(mixbounds),max(mixbounds),*dc]]])
u=pd.DataFrame(bounds,columns='rule reads unknown ABshift B6low B6high contrastLow contrastHigh mixLow mixHigh CASTlow CASThigh'.split())
save(u,'adrenal_bounds');print(u.round(3).to_string(index=False))

