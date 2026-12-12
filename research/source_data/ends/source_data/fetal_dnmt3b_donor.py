"""Evaluate shared Dlk1 acceptors in nine whole embryos from the Dnmt3b allelic series."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

root = Path(__file__).resolve().parent
def source(name):
    for folder in (root,root.parent,root.parents[2]/"output/manuscripts/Dlk1"):
        if (folder/name).is_file():return folder/name
    raise FileNotFoundError(name)

embryos = pd.read_table(source("figure_4_source.tsv")).set_index("sample_acc")
edges = pd.read_table(source("dlk1_perturbation_junctions.tsv.gz")).query("study=='SRP201807'")
assert len(embryos)==9 and embryos.groupby("genotype").size().eq(3).all()
for donor,group in [(109459833,"D"),(109459893,"C")]:
    table = edges[edges.intron_start1==donor].pivot_table(index="sample_acc",columns="intron_end1",values="reads",aggfunc="sum",fill_value=0).reindex(embryos.index)
    np.testing.assert_array_equal(table[109460111],embryos[group])
    np.testing.assert_array_equal(table[109460117],embryos[group+"2"])
    embryos[group+"_pair"] = 100*embryos[group+"2"]/(embryos[group]+embryos[group+"2"])
    embryos[group+"_all"] = 100*embryos[group+"2"]/table.sum(axis=1)
for rule in ["pair","all"]:
    embryos["difference_"+rule]=embryos["D_"+rule]-embryos["C_"+rule]
# Hold all C-pair reads fixed and rarefy the sparse D pair without replacement.
depth=int(embryos.D_pair_depth.min())
limit=np.floor(depth*embryos.C2/embryos.C_pair_depth).astype(int)
embryos["probability_positive_at_12"]=hypergeom.sf(limit,embryos.D_pair_depth,embryos.D2,depth)
cols=["genotype","FPKM","C","C2","D","D2","C_pair","D_pair","C_all","D_all","difference_pair","difference_all","probability_positive_at_12"]
embryos[cols].to_csv(root/"fetal_dnmt3b_donor_specimens.tsv",sep="\t")
# All 20 label allocations for each pair of three-embryo groups, treating embryos as units.
contrasts=[]
for left,right in [("WT","3bKO"),("WT","3bKI"),("3bKO","3bKI")]:
    subset=embryos[embryos.genotype.isin([left,right])]
    for field in ["C_pair","D_pair","difference_pair","difference_all"]:
        v=subset[field].to_numpy()
        obs=subset.groupby("genotype")[field].mean()
        delta=obs[right]-obs[left]
        null=[]
        for chosen in combinations(range(len(v)),3):
            mask=np.isin(np.arange(len(v)),chosen)
            null.append(v[mask].mean()-v[~mask].mean())
        contrasts.append([left,right,field,delta,np.mean(np.abs(null)>=abs(delta)-1e-10)])
out=pd.DataFrame(contrasts,columns=["reference","comparison","measure","difference_pp","two_sided_label_p"])
out.to_csv(root/"fetal_dnmt3b_donor_contrasts.tsv",sep="\t",index=False)
print(embryos.groupby("genotype")[["difference_pair","difference_all"]].mean().round(2))
print(out[out.measure=="difference_pair"].to_string(index=False))
print(embryos.probability_positive_at_12.prod())
