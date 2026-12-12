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

x=pd.read_table(s/'fetal_adrenal_raw_ends.tsv.gz')
x=x[x.upstream_spliced & x.archived_route.isin(['A','B','C','C2','D','D2'])].copy()
x['allele']=(x.cpg_allele+x.distal_allele).map({'CT':'B6','TC':'CAST'}).fillna('?')
x['ab']=x.archived_route.isin(['A','B'])
p=pd.read_table(o/'adrenal_samples.tsv').query('rule=="six"').copy()
def per(g):
 c=g[g.allele=='CAST'];u=g[g.allele=='?']
 return pd.Series(dict(lo=c.ab.sum()/(len(c)+(~u.ab).sum()),hi=(c.ab.sum()+u.ab.sum())/(len(c)+u.ab.sum())))
z=p.merge(pd.DataFrame([{'file':k,**per(t)}for k,t in x.groupby('file')]))
save(z,'adrenal_per_sample')
print(z[['file','adult','lo','hi']].round(4).to_string(index=False))
print(z[~z.adult].lo.min()-z[z.adult].hi.max())

