"""Plot site-resolved Dlk1 changes and held-out tissue intervals."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
profiles = pd.read_table(root / "fetal_region_cpg_focal_profiles.tsv")
scores = pd.read_table(root / "fetal_region_cpg_similarity.tsv")
held = scores[~scores.tissue.isin(["midbrain", "hindbrain"])]
offset = profiles.reference_C - 109459771
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "axes.spines.right": False, "axes.spines.top": False})
fig, axes = plt.subplots(2, 1, figsize=(7.1, 6.7), layout="constrained")
a, b = axes
colors = ["#245786", "#117969", "#a94c25"]
for i, (name, stage) in enumerate(zip(["midbrain", "hindbrain", "heart"], ["E12.5–13.5", "E15.5–16.5", "E12.5–13.5"])):
    points = a.scatter(offset, np.full(len(offset), 2-i), c=profiles[name], cmap="RdBu_r",
                       vmin=-30, vmax=30, s=32, edgecolors="#545454", linewidths=.3)
a.axvline(0, color="0.35", lw=.8, zorder=0)
a.set(yticks=[2,1,0], yticklabels=["Midbrain  E12.5–13.5","Hindbrain  E15.5–16.5","Heart  E12.5–13.5"],
      ylim=(-.6,2.65), xlabel="Position relative to chr12:109459771 (bp, mm10)")
a.set_title("a   Methylation changes across the Dlk1 splice region", loc="left", fontweight="bold")
fig.colorbar(points, ax=a, location="bottom", fraction=.09, pad=.02, extend="both",
             label="Change in bisulfite protection (percentage points)")
for passed, marker, label in [(True, "o", "≥20 donor reads per specimen"), (False, "^", "<20 in at least one specimen")]:
    z=held[(held.depth>=20)==passed]
    b.scatter(z["all"], -z.rna, s=33, marker=marker, edgecolors=colors[0],
              facecolors=colors[0] if passed else "white", label=label)
h=held[(held.tissue=="heart")&(held.start==12.5)].iloc[0]
b.annotate("Heart  E12.5–13.5",(h["all"],-h.rna),xytext=(7,-4),textcoords="offset points",color=colors[2])
b.axhline(0,color="0.6",lw=.8,zorder=0)
b.axvline(0,color="0.6",lw=.8,zorder=0)
b.set(xlabel="Cosine similarity to the two brain methylation profiles",ylabel="Loss of C donor share (percentage points)")
b.legend(loc="best", fontsize=8,frameon=False)
b.set_title(f"b   Transfer to {len(held)} intervals in ten other tissues",loc="left",fontweight="bold")
for ext in ["pdf","svg"]:
    fig.savefig(root / f"fetal_region_cpg_figure.{ext}")
