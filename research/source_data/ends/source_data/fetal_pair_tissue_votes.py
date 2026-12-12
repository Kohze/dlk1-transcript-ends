"""Independent directional votes conditional on the margins of each specimen."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

root = Path(__file__).resolve().parent
counts = pd.read_table(root / "fetal_pair_usage_tissues.tsv")
rows = []
for (cohort, tissue), group in counts.groupby(["cohort", "tissue"]):
    null = np.array([1.0])
    positive = 0
    for r in group.itertuples():
        total = r.C_total + r.D_total
        far = r.C_far + r.D_far
        difference = total*r.D_far - r.D_total*far
        if difference == 0:
            continue
        quotient, remainder = divmod(r.D_total*far, total)
        above = hypergeom.sf(quotient, total, far, r.D_total)
        below = hypergeom.cdf(quotient if remainder else quotient-1, total, far, r.D_total)
        prob = above/(above+below)
        null = np.convolve(null,[1-prob,prob])
        positive += int(difference>0)
    assert np.isclose(null.sum(),1)
    p = min(1.,2*min(null[positive:].sum(), null[:positive+1].sum()))
    rows.append(dict(cohort=cohort,tissue=tissue,decisive=len(null)-1,positive=positive,
                     expected_positive=null @ np.arange(len(null)),p=p))
tests = pd.DataFrame(rows)
tests["adjusted_p"] = false_discovery_control(tests.p)
tests.to_csv(root/"fetal_pair_tissue_votes.tsv",index=False,sep="\t")
print(tests.round(5).to_string(index=False))
