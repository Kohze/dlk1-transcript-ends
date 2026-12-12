"""Summarize Dlk1 chains using the same exon geometry in all three deposited chain tables."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_postnatal_linkage import HERE,J
def classify(ex):
    exon=sorted(ex)
    splices={(a[1],b[0]) for a,b in zip(exon,exon[1:])}
    route=[k for k,e in J.items() if e in splices]
    if any(a<=109459875 and b>=109460135 for a,b in exon):route.append('A')
    label=route[0] if len(route)==1 else 'unknown'
    segment=[(a,b) for a,b in exon if (label=='A' and a<=109459875 and b>=109460135) or (label in J and a==J[label][1])]
    contiguous=segment[-1][1] if segment else np.nan
    return dict(route=label,start=exon[0][0],end=exon[-1][1],route_end=contiguous,distal_endpoint=exon[-1][1]>=109462900,phased_distal=bool(contiguous>=109462900),upstream_spliced=(109458215,109459606) in splices)
def main():
    rows=[]
    def emit(source,sample,read,ex,barcode='',umi='',cluster='',pa=''):
        rows.append(dict(source=source,sample=sample,read=read,barcode=barcode,umi=umi,cluster=cluster,poly_a=pa,**classify(ex)))
    for r in pd.read_table(HERE/'fetal_postnatal_p7_reads.tsv').itertuples():
        emit('P7 PacBio GFF',r.gsm,r.read,[tuple(map(int,e.split('-'))) for e in r.exons.split(',')])
    cache=HERE.parent/'dlk1_postnatal_allinfo'
    allinfo=HERE/'fetal_postnatal_allinfo_reads.tsv.gz'
    for f in ([allinfo] if allinfo.exists() else cache.glob('*.tsv')):
        if f.name.endswith('.manifest.tsv'):continue
        for r in pd.read_table(f).itertuples():
            ex=[v.split('_') for v in r.exons.split(';%;') if v];assert all(c=='chr12' and st=='+' for c,a,b,st in ex)
            emit('Assigned ONT',r.sample,r.read,[(int(a)-1,int(b)) for c,a,b,st in ex],r.barcode,r.umi,r.cluster,r.poly_a)
    beds=HERE/'fetal_postnatal_bed_check.tsv'
    for f in ([beds] if HERE.name=='source_data' else (cache/'bed_regions').glob('*.tsv')):
        if f.name.endswith('.meta.tsv'):continue
        for r in pd.read_table(f).itertuples():
            emit('Corrected ONT BED',r.sample,r.read,[tuple(map(int,e.split('-'))) for e in r.exons.split(',')])
    z=pd.DataFrame(rows)
    assert not z.duplicated(['source','sample','read']).any()
    z.to_csv(HERE/'fetal_postnatal_chain_audit.tsv.gz',sep='\t',index=False)
    print(z.groupby(['source','route'])[['distal_endpoint','phased_distal']].agg(['size','sum']).to_string())
if __name__=='__main__':main()
