"""Plot co-protection on spanning fragments and its matched RNA comparison."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
root=Path(__file__).resolve().parent
dna=pd.read_table(root/"fetal_pair_cpg_fragment_joint.tsv")
pairs=pd.read_table(root/"fetal_pair_cpg_fragment_comparisons.tsv").query("first_depth>=5 and second_depth>=5")
fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(7.1,6.1),layout="constrained")
a.plot([0,100],[0,100],color=".55",lw=.8,ls="--")
a.scatter(100*dna.expected,100*dna.double,s=10+2*dna.depth,color="#186a72",alpha=.72)
a.set(xlabel="Expected double protection (%)",ylabel="Observed double protection (%)",title="(a) Spanning DNA fragments",xlim=(-4,104),ylim=(-4,104))
b.axhline(0,color=".6",lw=.8)
b.axvline(0,color=".6",lw=.8)
b.scatter(100*(pairs.second_excess-pairs.first_excess),pairs.delta_gap,color="#a35a33",s=32)
b.set(xlabel="Difference in excess co-protection (pp)",ylabel="Difference in D-minus-C usage gap (pp)",title="(b) Same-stage specimen pairs")
controls=pd.read_table(root/"fetal_pair_cpg_local_controls.tsv")
sites=[109460047,109460107]
focal=controls[(controls.a==sites[0])&(controls.b==sites[1])].iloc[0]
local=controls[~controls.a.isin(sites)&~controls.b.isin(sites)]
for ax,metric,title,label in [
    (c,"excess_pp","(c) Absolute co-protection","Excess double protection (pp)"),
    (d,"fraction_max","(d) Margin-adjusted co-protection","Fraction of attainable excess")]:
    ax.scatter(local.distance,local[metric],s=17,c="#647279",alpha=.7)
    ax.scatter(60,focal[metric],s=55,marker="D",c="#a35a33",label="Acceptor pair")
    ax.set(title=title,xlabel="Distance between CpGs (bp)",ylabel=label,xticks=[50,55,60,65,70])
    ax.legend(loc="best",frameon=False,fontsize=8)
for ax in (a,b,c,d):ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/("fetal_pair_cpg_fragment_figure."+ext))
