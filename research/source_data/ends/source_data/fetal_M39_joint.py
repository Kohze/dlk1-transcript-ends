"""Fit both proximal C2 ends together with the native M39 catalogue on each training fold."""
from pathlib import Path
import pandas as pd
from fetal_postnatal_M39 import native
from fetal_position_test import score_positions

root = Path(__file__).resolve().parent
catalogue = native()
c2, = [chain for form,chain in catalogue if form == 'C2']
models = catalogue + [('C2', (*c2[:-1], (c2[-1][0], end))) for end in [109460381,109460622]]
weights = []
score_positions({'both ends': models}, 'both ends', 'fetal_M39_joint', fold_weights=weights)
pd.DataFrame(weights).to_csv(root / 'fetal_M39_joint_fold_weights.tsv', sep='\t', index=False)
