"""Read the strain-informative bases on either side of the apparent deletions."""
from pathlib import Path
import pandas as pd
from fetal_adrenal_distal_routes import cache
from fetal_postnatal_linkage import ref

root=Path(__file__).resolve().parent
variants=pd.read_table(root/'fetal_postnatal_cast_variants.tsv')
blocks=pd.read_table(root/'fetal_adrenal_distal_blocks.tsv')
rows=[]
for (file,read,route),g in blocks.groupby(['file','read','route']):
    seq=pd.read_table(cache/(file+'_phase_molecules.tsv.gz')).set_index('read').at[read,'read_sequence'].encode()
    for v in variants.itertuples():
        if getattr(v,'filter')!='PASS' or len(v.B6)!=1 or len(v.CAST)!=1:continue
        for k in [7,9,12]:
            start,end=v.pos0-k,v.pos0+k+1
            near=variants[variants.pos0.between(start,end-1)]
            if any((near.B6.str.len()!=1)|(near.CAST.str.len()!=1)|(near['filter']!='PASS')):continue
            b6=ref(start,end);cast=bytearray(b6)
            for u in near.itertuples():cast[u.pos0-start]=ord(u.CAST)
            for hap,word in [('B6',b6),('CAST',bytes(cast))]:
                # Restrict the probe to a unique location in the locus on that background.
                refword=ref(109452800,109463800)
                if refword.count(b6)!=1 or (hap=='CAST' and refword.count(word)>0):continue
                if seq.count(word)==1:
                    rows.append(dict(file=file,read=read,route=route,pos0=v.pos0,hap=hap,flank=k,query_position=seq.index(word)+k))
out=pd.DataFrame(rows)
out.to_csv(root/'fetal_adrenal_distal_alleles.tsv',sep='\t',index=False)
print(out[out.flank==9].to_string(index=False))
