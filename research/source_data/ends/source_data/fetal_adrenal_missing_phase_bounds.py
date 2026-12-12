"""Bound the CAST minus B6 C2 share when both-marker haplotypes are missing."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
files = list(root.glob('ENCFF*_phase_molecules.tsv.gz')) or list((root.parent / 'dlk1_adrenal_pacbio').glob('ENCFF*_phase_molecules.tsv.gz'))
reads = pd.concat(pd.read_table(path) for path in files)
assert reads.read.is_unique and reads.accession.nunique() == 8
reads = reads[reads.upstream_spliced & reads.route.isin(['C', 'C2'])].copy()
reads['hap'] = (reads.cpg_allele + reads.distal_allele).map({'TC':'CAST', 'CT':'B6'}).fillna('unassigned')
rows = []
for specimen, group in reads.groupby('accession'):
    counts = group.groupby(['hap', 'route']).size()
    a, b, c, d, u, v = [counts.get((h, r), 0) for h in ['CAST', 'B6', 'unassigned'] for r in ['C2', 'C']]
    # The difference increases monotonically as missing C2 goes to CAST or missing C goes to B6.
    rows.append(dict(specimen=specimen, CAST_C2=a, CAST_C=b, B6_C2=c, B6_C=d, missing_C2=u, missing_C=v,
                     lower=100*(a/(a+b+v) - (c+u)/(c+d+u)), observed=100*(a/(a+b)-c/(c+d)),
                     upper=100*((a+u)/(a+b+u) - c/(c+d+v))))
out = pd.DataFrame(rows)
assert (out.lower <= out.observed + 1e-10).all() and (out.upper >= out.observed - 1e-10).all()
out.to_csv(root / 'fetal_adrenal_missing_phase_bounds.tsv', sep='\t', index=False)
print(out[['lower','observed','upper']].mean())
