"""Predict Ferron et al. (2011) splice-PCR products on the archived mm10 M21 exon chains."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
inputs = root if root.name == 'source_data' else root.parents[2]/'output/manuscripts/Dlk1/source_data'
header, *lines = (inputs/'fetal_clone_reference.fa').read_text().splitlines()
assert header == '>mm10 chr12:109452800-109463800 zero-based half-open'
sequence = ''.join(lines).upper()
forward = 'CTGCACACCTGGGTTCTCTG'
reverse = 'TCCTCATCACCAGCCTCCTT'
target = reverse.translate(str.maketrans('ACGT','TGCA'))[::-1]
assert sequence.count(forward) == sequence.count(target) == 1
rows = []
for model in pd.read_table(inputs/'dlk1_annotation.tsv').itertuples():
    exons = [tuple(map(int, pair.split('-'))) for pair in model.exons1.split(',')]
    cdna = ''.join(sequence[a-1-109452800:b-109452800] for a,b in exons)
    i,j = cdna.find(forward),cdna.find(target)
    rows.append((model.transcript_id,model.form,j+len(target)-i if 0<=i<j else pd.NA))
table = pd.DataFrame(rows,columns=['M21_transcript','route','predicted_bp'])
table['predicted_bp'] = table.predicted_bp.astype('Int64')
assert table[table.route.isin(['C','C2'])].set_index('route').predicted_bp.to_dict()=={'C':591,'C2':585}
table.to_csv(root/'fetal_ferron_splice_assay.tsv', index=False, sep='\t')
