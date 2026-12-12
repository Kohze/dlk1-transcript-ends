"""Map the Miller and Cole RT-PCR assay (2014, p. 69) to mouse Dlk1 exon chains."""
from pathlib import Path
import pandas as pd

def run(root):
    header,*lines=(root/'fetal_clone_reference.fa').read_text().splitlines()
    assert header=='>mm10 chr12:109452800-109463800 zero-based half-open'
    start=109452800
    seq=''.join(lines).upper()
    forward='CACCTGGGTTCTCTGGAAAG'
    reverse='ACGCCCAGGATGGTGAAG'
    target=reverse.translate(str.maketrans('ACGT','TGCA'))[::-1]
    assert seq.count(forward)==seq.count(target)==1
    records=[]
    m21=root/'dlk1_annotation.tsv'
    if not m21.exists():m21=root.parent/m21.name
    models=pd.read_table(root/'fetal_postnatal_M39_models.tsv')
    native=[]
    for row in pd.read_table(m21).itertuples():
        exons=[(int(v.split('-')[0])-1,int(v.split('-')[1])) for v in row.exons1.split(',')]
        native.append(('M21',row.transcript_id,row.form,exons))
    for row in models.itertuples():
        exons=[tuple(map(int,v.split('-'))) for v in row.exons.split(',')]
        native.append(('M39',row.transcript,row.route,exons))
        if row.route=='C2':
            for end in [109460381,109460446,109460499,109460622]:
                native.append(('M39 modified',row.transcript,'C2',exons[:-1]+[(exons[-1][0],end)]))
    for release,tx,route,exons in native:
        assert all(start<=a<b<=start+len(seq) for a,b in exons)
        transcript=''.join(seq[a-start:b-start] for a,b in exons)
        i,j=transcript.find(forward),transcript.find(target)
        records.append(dict(catalog=release,transcript=tx,route=route,end_exclusive=exons[-1][1],
                            forward_start0=start+seq.index(forward),reverse_end_exclusive=start+seq.index(target)+len(target),
                            forward_match=i>=0,reverse_match=j>=0,product_bp=j+len(target)-i if 0<=i<j else None))
    result=pd.DataFrame(records)
    result['product_bp']=result.product_bp.astype('Int64')
    result.to_csv(root/'fetal_embryo_amplicons.tsv',sep='\t',index=False)
    print(result.groupby(['catalog','route']).product_bp.unique())
if __name__=='__main__':run(Path(__file__).resolve().parent)
