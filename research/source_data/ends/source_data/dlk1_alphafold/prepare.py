"""Use identical homologs and remove reference-aligned columns for each in-frame splice event."""
from pathlib import Path
import numpy as np
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
import csv
root=Path(__file__).resolve().parent
records=list(SeqIO.parse(root/'uniprot_DLK1.fasta','fasta'))
ref=str(next(r.seq for r in records if r.id.split('|')[1]=='P80370'))
assert len(ref)==383
align=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
seqs=[('P80370',ref)]
seen={ref}
for r in records:
    s=str(r.seq)
    if s in seen or not 285<=len(s)<=480 or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):continue
    ix=align.align(ref,s)[0].indices
    a,b=ix[:,(ix[0]>=0)&(ix[1]>=0)]
    if len(a)<.8*len(ref) or sum(ref[i]==s[j] for i,j in zip(a,b))<.45*len(a):continue
    line=['-']*len(ref)
    for i,j in zip(a,b):line[i]=s[j]
    seqs.append((r.id,''.join(line)));seen.add(s)
rows=[]
(root/'msa').mkdir(exist_ok=True)
for label,end in [('reference',228),('del219',301),('del225',303),('del303',329)]:
    project=lambda s:s[:228]+s[end:]
    out=[];unique=set()
    for name,s in seqs:
        row=project(s)
        if row not in unique:
            out.append((name,row));unique.add(row)
    # First header controls output name.
    out[0]=(label,out[0][1])
    (root/'msa'/(label+'.a3m')).write_text(''.join(f'>{k}\n{s}\n' for k,s in out))
    rows.append([label,len(out[0][1]),len(out),out[0][1]])
with (root/'input_sequences.tsv').open('w',newline='') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['form','residues','distinct_projected_rows','sequence']);w.writerows(rows)
print([(r[0],r[1],r[2]) for r in rows])
