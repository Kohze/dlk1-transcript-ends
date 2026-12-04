"""Test whether the D-donor terminal CpG tracks D-donor usage within matched ENCODE tissues and dates."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,binomtest
root=Path(__file__).resolve().parent
dna=pd.read_table(root/"fetal_region_cpg_specimens.tsv.gz").query("reference_C==109459830 and depth>=5")
path=root/"dlk1_encode_junctions.tsv.gz"
if not path.exists():path=root.parent/path.name
rna=pd.read_table(path).query("intron_start1 in [109459833,109459893]")
assert not rna.duplicated(["rail_id","intron_start1","intron_end1"]).any()
counts=rna.pivot_table(index=["biosample","tissue","age"],columns="intron_start1",values="reads",aggfunc="sum",fill_value=0)
counts.columns=["D","C"]
data=dna.merge(counts.reset_index(),on=["biosample","tissue","age"],validate="one_to_one")
data["total"]=data.C+data.D
data["D_pct"]=100*data.D/data.total
data.to_csv(root/"fetal_auclair_encode_donor_specimens.tsv",sep="\t",index=False)
pairs=[]
for (tissue,age),g in data.groupby(["tissue","age"]):
    if len(g)!=2:continue
    a,b=g.sort_values(["methylation","biosample"]).itertuples()
    pairs.append(dict(tissue=tissue,age=age,low=a.biosample,high=b.biosample,min_depth=min(a.total,b.total),
                      delta_dna=b.methylation-a.methylation,delta_donor=b.D_pct-a.D_pct))
pairs=pd.DataFrame(pairs)
pairs.to_csv(root/"fetal_auclair_encode_donor_pairs.tsv",sep="\t",index=False)
for minimum in [10,20,50]:
    d=data[data.total>=minimum]
    g=pairs.query("min_depth>=@minimum and delta_dna>0 and delta_donor!=0")
    pos=sum(g.delta_donor>0)
    print(minimum,len(d),d.tissue.nunique(),spearmanr(d.methylation,d.D_pct),len(g),pos,binomtest(pos,len(g)).proportion_ci(),g.delta_donor.median())

