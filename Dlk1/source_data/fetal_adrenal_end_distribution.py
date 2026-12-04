"""Compare complete mapped endpoint distributions, conditioning on route counts per specimen."""
from pathlib import Path
import numpy as np
import pandas as pd

def run(root):
    raw = pd.read_table(root / 'fetal_adrenal_raw_ends.tsv.gz')
    strict = raw[raw.outer_agrees & raw.route.eq(raw.route24) & raw.route.isin(['C', 'C2']) & raw.end0.notna()].copy()
    assert not strict.duplicated(['file', 'read']).any()
    rng = np.random.default_rng(20261202)
    curves, results = [], []
    for label, frame in [('strict', strict), ('upstream_spliced', strict[strict.upstream_spliced])]:
        grid = np.sort(frame.end0.unique()).astype(int)
        observed, null, specimens = [], [], []
        for specimen, g in frame.groupby('file'):
            is_c = g.route.eq('C').to_numpy()
            n, m = is_c.sum(), (~is_c).sum()
            if min(n, m) == 0:
                continue
            idx = np.searchsorted(grid, g.end0)
            total = np.bincount(idx, minlength=len(grid))
            def difference(counts):
                return np.cumsum(counts / n - (total - counts) / m, axis=-1)
            empirical = difference(np.bincount(idx[is_c], minlength=len(grid)))
            observed.append(empirical)
            specimens.append(specimen)
            null.append(difference(rng.multivariate_hypergeometric(total, n, size=19999)))
            curves.extend((label, specimen, x, y, n, m) for x, y in zip(grid, empirical))
        average = np.mean(observed, axis=0)
        maximum = np.abs(average).max()
        null_max = np.abs(np.mean(null, axis=0)).max(axis=1)
        at = np.abs(average).argmax()
        results.append((label, len(specimens), int(frame.route.eq('C').sum()), int(frame.route.eq('C2').sum()), grid[at], average[at], (1 + (null_max >= maximum-1e-12).sum())/20000))
    pd.DataFrame(curves, columns=['rule','file','end0','cdf_C_minus_C2','n_C','n_C2']).to_csv(root/'fetal_adrenal_end_cdf.tsv', sep='\t', index=False)
    out = pd.DataFrame(results, columns=['rule','specimens','reads_C','reads_C2','peak_end0','peak_difference','permutation_p'])
    out.to_csv(root/'fetal_adrenal_end_distribution.tsv', sep='\t', index=False)
    print(out.to_string(index=False))
if __name__ == '__main__':
    run(Path(__file__).resolve().parent)

