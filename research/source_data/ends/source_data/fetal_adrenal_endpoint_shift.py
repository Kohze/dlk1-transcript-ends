"""Invert a specimen-stratified permutation test for a common integer shift in C ends."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

def estimate(frame, label, rng):
    # The same assignments are reused for every candidate shift and the two tails.
    samples = []
    draws = 19999
    for _, g in frame.groupby('file'):
        c = g.loc[g.route.eq('C'), 'end0'].to_numpy(dtype=int)
        c2 = g.loc[g.route.eq('C2'), 'end0'].to_numpy(dtype=int)
        n, m = len(c), len(c2)
        assert min(n, m) > 0
        indices = np.argpartition(rng.random((draws, n+m)), n-1, axis=1)[:, :n]
        samples.append((c, c2, indices))
    rows = []
    for shift in range(-20, 21):
        observed = 0.
        permuted = np.zeros(draws)
        for c, c2, indices in samples:
            n, m = len(c), len(c2)
            ranks = rankdata(np.r_[c-shift, c2])
            offset = n*(n+1)/2
            observed += (ranks[:n].sum()-offset)/(n*m)
            permuted += (ranks[indices].sum(axis=1)-offset)/(n*m)
        left = (1+np.sum(permuted <= observed+1e-12))/(draws+1)
        right = (1+np.sum(permuted >= observed-1e-12))/(draws+1)
        rows.append((label,shift,observed/len(samples),left,right,min(1.,2*min(left,right))))
    return rows

def run(root):
    raw = pd.read_table(root/'fetal_adrenal_raw_ends.tsv.gz')
    strict = raw[raw.outer_agrees & raw.route.eq(raw.route24) & raw.route.isin(['C','C2']) & raw.end0.notna()]
    rng = np.random.default_rng(20261202)
    rows = []
    for label, frame in [('strict',strict),('upstream_spliced',strict[strict.upstream_spliced]),('exact_to_read_end',strict[strict.unaligned.isna()])]:
        rows.extend(estimate(frame,label,rng))
    table = pd.DataFrame(rows,columns=['rule','shift_bp','probability_C_later_after_adjustment','left_p','right_p','two_sided_p'])
    for label, group in table.groupby('rule'):
        keep = group.loc[group.two_sided_p > .05,'shift_bp']
        assert len(keep) and keep.max()-keep.min()+1 == len(keep)
        assert keep.min()>-20 and keep.max()<20
        print(label,keep.min(),keep.max(),group.loc[group.shift_bp.eq(0)].to_dict('records'))
    table.to_csv(root/'fetal_adrenal_endpoint_shift.tsv',sep='\t',index=False)
if __name__ == '__main__':
    run(Path(__file__).resolve().parent)

