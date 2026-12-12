"""Display the coverage and major-route agreement of the fixed 15-gene panel."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

root=Path(__file__).resolve().parent
t=pd.read_table(root/"fetal_six_base_expanded.tsv")
original=pd.read_table(root/"fetal_six_base_panel.tsv")
check=t.merge(original,on=["gene","file_accession"],suffixes=("","_old"),validate="one_to_one")
assert len(check)==120
for col in ["low_reads","high_reads","low_tpm","high_tpm"]:
    assert check[col].equals(check[col+"_old"])
t["extension"]=~t.file_accession.isin(original.file_accession)
t["covered"]=t.total.ge(20)&t.tpm_pct.notna()
t["balanced"]=t.covered&t.junction_pct.between(20,80)
t["reversal"]=t.covered&((t.junction_pct-50)*(t.tpm_pct-50)<0)
metrics=["covered","balanced","reversal"]
summary=t.groupby(["extension","gene"])[metrics].sum().reset_index()
summary.to_csv(root/"fetal_six_base_expanded_summary.tsv",sep="\t",index=False)
print(summary.groupby("extension")[metrics].sum())
print(t[t.balanced|t.reversal][["gene","tissue","age","total","junction_pct","tpm_pct","reversal"]].round(1).to_string(index=False))
fig,(a,b)=plt.subplots(1,2,figsize=(8,4.2),layout="constrained")
z=summary[summary.extension].sort_values("covered")
a.barh(z.gene,z.covered,color="#aab4bc",label="Depth-qualified")
a.barh(z.gene,z.balanced,color="#196e73",label="Both routes at least 20%")
a.legend(frameon=False,fontsize=7)
a.set_xlabel("Additional fetal libraries")
a.set_title("a   Coverage across fifteen genes",loc="left",fontsize=10)
for balanced,color,label in [(False,"#929ba2","Other qualified libraries"),(True,"#196e73","Both routes at least 20%")]:
    v=t[t.extension&t.covered&(t.balanced==balanced)]
    b.scatter(v.junction_pct,v.tpm_pct,color=color,s=12,alpha=.7,label=label)
b.plot([0,100],[0,100],color=".45",ls=":",lw=.8)
b.axvline(50,color=".75",lw=.8)
b.axhline(50,color=".75",lw=.8)
b.annotate("Tjp2, E16.5 intestine",xy=(100,54.5),xytext=(36,66),
           arrowprops={"arrowstyle":"->","color":".3","lw":.8},fontsize=8)
b.set(xlabel="Junction share (%)",ylabel="M21 transcript share (%)",xlim=(-3,103),ylim=(-3,103))
b.legend(frameon=False,fontsize=7,loc="lower right")
b.set_title("b   Higher-coordinate acceptor",loc="left",fontsize=10)
for ax in (a,b):ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/f"fetal_six_base_expanded_figure.{ext}",bbox_inches="tight")
