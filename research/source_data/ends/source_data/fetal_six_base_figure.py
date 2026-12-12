"""Display the coverage-based selection and all three Tmem234 measurements."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

root=Path(__file__).resolve().parent
rank=pd.read_table(root/"fetal_six_base_candidates.tsv")
lib=pd.read_table(root/"fetal_six_base_validation.tsv").merge(
    pd.read_table(root/"fetal_six_base_recount.tsv"),left_on="quant",right_on="file_accession",validate="one_to_one")
lib=lib.sort_values(["tissue","age","quant"])
lib["recount"]=100*lib["129607461"]/(lib["129607455"]+lib["129607461"])
fig,grid=plt.subplots(2,2,figsize=(7.4,6.1),layout="constrained")
a,b,c,d=grid.ravel()
a.scatter(range(1,len(rank)+1),rank.min_pooled_count,s=20,color="#53565c")
a.scatter(1,rank.min_pooled_count.iloc[0],s=28,color="#a65a30")
a.annotate(rank.gene.iloc[0],(1,rank.min_pooled_count.iloc[0]),xytext=(8,0),textcoords="offset points")
a.set(xticks=[1,5,10,15],xlabel="Rank by pooled abundance",ylabel="Minimum pooled expected count")
a.set_title("a   Eligible terminal splice choices",loc="left",fontsize=10)
for col,marker,color,label,offset in [("fragment_share","o","#167477","ENCODE junctions",-.14),("recount","^","#53565c","recount3 junctions",0),("tpm_share","s","#a65a30","M21 transcript TPM",.14)]:
    b.scatter([i+offset for i in range(len(lib))],lib[col],marker=marker,color=color,label=label,s=21)
b.set(xticks=range(8),xticklabels=[f"{t[:2].upper()} {age}" for t,age in zip(lib.tissue,lib.age)],ylabel="Distal acceptor share (%)")
b.tick_params(axis="x",rotation=45)
b.set_title("b   Tmem234 in eight fetal libraries",loc="left",fontsize=10)
b.legend(frameon=False,fontsize=7)
panel=pd.read_table(root/"fetal_six_base_panel.tsv").query("total>=20")
for i,(gene,g) in enumerate(panel.groupby("gene")):
    c.scatter(g.error_pp,[i+0.035*(j-(len(g)-1)/2) for j in range(len(g))],s=15,color="#167477")
names=sorted(panel.gene.unique())
c.axvline(0,color=".6",ls=":",lw=.8)
c.set(yticks=range(len(names)),yticklabels=names,xlabel="TPM minus junction share (pp)")
c.set_title("c   All pairs with at least 20 reads",loc="left",fontsize=10)
check=pd.read_table(root/"fetal_six_base_validation_Mier2.tsv").sort_values(["tissue","age","quant"])
for i,r in enumerate(check.itertuples()):
    d.plot([i,i],[r.tpm_share,r.fragment_share],color=".75")
    d.scatter(i,r.tpm_share,marker="s",color="#a65a30",s=20)
    d.scatter(i,r.fragment_share,marker="o",color="#167477",s=20)
d.set(xticks=range(8),xticklabels=[f"{t[:2].upper()} {age}" for t,age in zip(check.tissue,check.age)],ylabel="Higher-coordinate acceptor share (%)",ylim=(59,103))
d.tick_params(axis="x",rotation=45)
d.set_title("d   Mier2 in the original alignments",loc="left",fontsize=10)
for ax in (a,b,c,d):ax.spines[["top","right"]].set_visible(False)
for ext in ["pdf","svg"]:fig.savefig(root/f"fetal_six_base_figure.{ext}",bbox_inches="tight")
