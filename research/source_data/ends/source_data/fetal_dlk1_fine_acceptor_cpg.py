"""Compare the two internal acceptor choices at the same C donor in specimen-matched ENCODE and perturbed limb."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
raw=pd.read_table((root if root.name=="source_data" else root.parent)/"dlk1_encode_junctions.tsv.gz")
raw["day"]=pd.to_numeric(raw.age.astype(str).str.removeprefix("E"),errors="coerce")
rna=raw[raw.intron_start1==109459893].pivot_table(index=["biosample","tissue","day"],columns="intron_end1",values="reads",aggfunc="sum",fill_value=0)
for label,a,b in [("near",109460042,109460045),("far",109460111,109460117)]:
    rna[label+"_n"]=rna[a]+rna[b]
    rna[label]=100*rna[b]/rna[label+"_n"]
m=pd.read_table(root/"fetal_region_cpg_specimens.tsv.gz")
rows=[]
for pos in [109459830,109460047,109460107]:
    one=m[m.reference_C==pos].rename(columns={"age":"day"}).merge(rna.reset_index(),on=["biosample","tissue","day"],validate="one_to_one")
    for (t,day),g in one.groupby(["tissue","day"]):
        if len(g)!=2:continue
        low,high=g.sort_values(["methylation","biosample"]).to_dict("records")
        rows.append(dict(pos=pos,tissue=t,day=day,low=low["biosample"],high=high["biosample"],dna_depth=g.depth.min(),
                         methyl_change=high["methylation"]-low["methylation"],near_n=g.near_n.min(),far_n=g.far_n.min(),
                         near_change=high["near"]-low["near"],far_change=high["far"]-low["far"]))
d=pd.DataFrame(rows)
d.to_csv(root/"fetal_dlk1_fine_acceptor_cpg_pairs.tsv",sep="\t",index=False)
out=[]
for site,g in d.groupby("pos"):
    for n in [5,10,20]:
        for label in ["near","far"]:
            z=g[(g.dna_depth>=5)&(g.methyl_change>0)&(g[label+"_n"]>=n)]
            delta=z[label+"_change"]
            out.append(dict(site=site,choice=label,min_RNA=n,pairs=len(z),tissues=z.tissue.nunique(),higher=(delta>0).sum(),lower=(delta<0).sum(),median=delta.median()))
summary=pd.DataFrame(out)
summary.to_csv(root/"fetal_dlk1_fine_acceptor_cpg_summary.tsv",sep="\t",index=False)
print(summary.to_string(index=False))
z=pd.read_table(root/"fetal_limb_rna_junction_counts.tsv").query("mate==0").copy()
z["near"]=100*z.C045/(z.C042+z.C045)
z["far"]=z.C_117_within_far_pct
z["difference"]=z.far-z.near
for k,g in z.groupby("overhang"):
    ko=g.genotype.eq("deltaDNMT3B");v=g.difference.to_numpy();obs=v[ko].mean()-v[~ko].mean()
    null=[]
    for ix in combinations(range(len(g)),2):
        mask=np.isin(np.arange(len(g)),ix);null.append(v[mask].mean()-v[~mask].mean())
    print(k,g.groupby("genotype")[["near","far","difference"]].mean(),obs,np.mean(abs(np.array(null))>=abs(obs)-1e-10))
z[["gsm","overhang","genotype","near","far","difference"]].to_csv(root/"fetal_dlk1_limb_internal_choices.tsv",sep="\t",index=False)
