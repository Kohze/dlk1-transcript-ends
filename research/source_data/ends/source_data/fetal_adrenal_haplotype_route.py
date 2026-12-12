"""Estimate allele-associated C2:C odds conditional on each hybrid adrenal specimen."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_adrenal_site_tests import estimate

root=Path(__file__).resolve().parent
meta=pd.read_table(root/'fetal_adrenal_end_manifest.tsv')
assert len(meta)==8 and meta.summary.str.contains('B6CASTF1/J',regex=False).all()
raw=pd.read_table(root/'fetal_adrenal_raw_ends.tsv.gz')
assert raw.read.is_unique
files=list(root.glob('ENCFF*_phase_molecules.tsv.gz')) or list((root.parent/'dlk1_adrenal_pacbio').glob('ENCFF*_phase_molecules.tsv.gz'))
cols=['accession','read','route','upstream_spliced','cpg_allele','distal_allele']
reads=pd.concat([pd.read_table(f,usecols=cols) for f in files],ignore_index=True)
assert reads.read.is_unique and set(reads.accession)==set(meta.accession)
reads=reads[reads.upstream_spliced & reads.route.isin(['C','C2'])].copy()
reads=reads.merge(raw[['read','file','route24','outer_agrees']],how='left',on='read',validate='one_to_one')
strict=reads.outer_agrees.eq(True)&reads.route.eq(reads.route24)&reads.accession.eq(reads.file)
reads['both']=(reads.cpg_allele+reads.distal_allele).map({'TC':'CAST','CT':'B6'})
reads['proximal']=reads.cpg_allele.map({'T':'CAST','C':'B6'})
reads['distal']=reads.distal_allele.map({'C':'CAST','T':'B6'})
counts=[]; estimates=[]
for rule,frame in [('archived',reads),('strict',reads[strict])]:
    for phase in ['both','proximal','distal']:
        z=frame.dropna(subset=[phase]).copy()
        counts.append(z.groupby(['accession',phase,'route']).size().rename('n').rename_axis(['accession','haplotype','route']).reset_index().assign(rule=rule,phase=phase))
        # The existing conditional 2x2 routine counts the intersection of route C and site 2.
        # Encode these as focal C2 usage and CAST origin to obtain the CAST:B6 C2:C odds ratio.
        encoded=z.assign(route=z.route.map({'C2':'C','C':'other'}),site=np.where(z[phase].eq('CAST'),2,1))
        for omit in ['none',*meta.accession]:
            sub=encoded[encoded.accession.ne(omit)]
            estimates.append(dict(rule=rule,phase=phase,omit=omit,n=len(sub),**estimate(sub,'accession')))
out=pd.concat(counts,ignore_index=True)
out.to_csv(root/'fetal_adrenal_haplotype_route_counts.tsv',sep='\t',index=False)
res=pd.DataFrame(estimates)
res.to_csv(root/'fetal_adrenal_haplotype_route_estimates.tsv',sep='\t',index=False)
print(res[res.omit.eq('none')].round(3).to_string(index=False))
z=res.query("rule=='archived' and phase=='both' and omit!='none'")
print('one-out range',z.odds.min(),z.odds.max())
print(out.query("rule=='archived' and phase=='both'").groupby(['haplotype','route']).n.sum())
