"""Separate transcript-share differences within and between Mier2 model classes."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
t=pd.read_table(root/"fetal_mier2_model_sensitivity.tsv")
t["long_residual"]=t.long_tpm_high_pct-t.junction_pct
t["short_contribution"]=t.short_pct_total_tpm/100*(t.short_tpm_high_pct-t.long_tpm_high_pct)
t["total_residual"]=t.tpm_pct-t.junction_pct
assert np.allclose(t.total_residual,t.short_contribution+t.long_residual)
t.to_csv(root/"fetal_mier2_share_partition.tsv",sep="\t",index=False)
print(t[["long_residual","short_contribution","total_residual"]].describe().round(2))
