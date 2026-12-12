"""Mier2 acceptor usage before and after transcript-length normalization."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
s=pd.read_table(root/"fetal_mier2_model_sensitivity.tsv")
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.8),layout="constrained")
a.plot([0,100],[0,100],":",color=".55")
for field,color,label in [("all_tpm_high_pct","#a34f32","All six models"),("long_tpm_high_pct","#176b70","Two 14-exon models")]:
    a.scatter(s.junction_pct,s[field],s=13,alpha=.55,color=color,label=label)
a.set(xlim=(64,102),ylim=(48,102),xlabel="Junction reads using higher acceptor (%)",ylabel="Transcript TPM share (%)",title="a   Acceptor usage by library")
a.legend(frameon=False,fontsize=7,loc="lower right")
fields=["all_tpm_high_pct","all_expected_count_high_pct","long_tpm_high_pct"]
delta=s[fields].sub(s.junction_pct,axis=0).abs()
for row in delta.to_numpy():b.plot(range(3),row,color=".65",alpha=.22,lw=.6)
b.plot(range(3),delta.mean(),"-o",color="#154f53",lw=2,ms=5)
b.set(xticks=range(3),xticklabels=["All models\nTPM","All models\nfragments","Long models\nTPM"],ylabel="Absolute difference (percentage points)",title="b   Same fitted allocations")
for ax in (a,b):ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/("fetal_mier2_allocation_figure."+ext))
