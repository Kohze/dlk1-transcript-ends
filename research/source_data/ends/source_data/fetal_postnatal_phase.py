"""Classify independent site evidence and distal haplotypes without inferring parental origin."""
from fetal_postnatal_linkage import HERE,ref,rc,raw_files
import pandas as pd
def main():
    variants=pd.read_table(HERE/'fetal_postnatal_cast_variants.tsv')
    valid=variants[(variants['filter']=='PASS') & variants.B6.str.len().eq(1) & variants.CAST.str.len().eq(1)]
    words={}
    for v in valid.itertuples():
        a=v.pos0
        # Both haplotypes include neighboring CAST/EiJ SNPs in the probe, when present.
        left=a-9;right=a+10
        nearby=variants[(variants.pos0>=left)&(variants.pos0<right)]
        if (nearby.B6.str.len().ne(1)|nearby.CAST.str.len().ne(1)|(nearby['filter']!='PASS')).any():continue
        one=ref(left,right);two=bytearray(one)
        for u in nearby.itertuples():two[u.pos0-left]=ord(u.CAST)
        words[a]={'B6':one,'CAST':bytes(two)}
    z=pd.read_table(HERE/'fetal_postnatal_encode_linkage.tsv.gz')
    data=[]
    for f in raw_files():
        v=pd.read_table(f).merge(z[['file','read','route','distal']],on=['file','read'])
        for r in v.itertuples():
            s=r.sequence.encode()
            for a,d in words.items():
                hit=[k for k,w in d.items() if w in s or rc(w) in s]
                if len(hit)==1:data.append(dict(file=r.file,read=r.read,route=r.route,distal=r.distal,pos0=a,allele=hit[0]))
    out=pd.DataFrame(data,columns=['file','read','route','distal','pos0','allele'])
    out.to_csv(HERE/'fetal_postnatal_encode_alleles.tsv.gz',sep='\t',index=False)
    if len(out):
        loc=out.groupby(['file','read']).agg(sites=('pos0','size'),alleles=('allele','nunique'),first=('allele','first')).reset_index()
        print(loc.groupby(['sites','alleles','first']).size())
if __name__=='__main__':main()
