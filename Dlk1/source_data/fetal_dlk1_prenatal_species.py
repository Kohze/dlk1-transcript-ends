"""Compare specimen-level homologous local splice choices in prenatal human and mouse organs."""
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
human=pd.read_table(root/"fetal_dlk1_human_local_junctions.tsv.gz")
libs=pd.read_table(root/"fetal_dlk1_human_libraries.tsv")
libs["stage"]=libs.sample_title.str.split(".").str[-2]
libs["tissue"]=libs.sample_title.str.split(".").str[-3].str.lower()
libs["sample"]=libs.sample_acc
assert libs["sample"].is_unique
libs=libs[libs.stage.str.fullmatch(r"CS\d+|\d+w")]
h=human[human.strand=="+"].pivot_table(index="sample_acc",columns=["start","end"],values="reads",aggfunc="sum",fill_value=0)
m=pd.read_table((root if root.name=="source_data" else root.parent)/"dlk1_independent_junctions.tsv.gz").query("phase=='embryo'")
mt=m[["unit","tissue","age"]].drop_duplicates().rename(columns={"unit":"sample","age":"stage"})
assert mt["sample"].is_unique
mp=m.pivot_table(index="unit",columns=["intron_start1","intron_end1"],values="reads",aggfunc="sum",fill_value=0)
parts=[]
for species,cohort,z,ds,ac in [("human",libs,h,[100734369,100734429],[100734578,100734581,100734647,100734653]),("mouse",mt,mp,[109459833,109459893],[109460042,109460045,109460111,109460117])]:
    t=cohort.set_index("sample")[["stage","tissue"]].copy()
    for donor,start in zip("DC",ds):
        for label,end in zip(["near1","near2","C","C2"],ac):t[donor+label]=z.get((start,end),pd.Series(dtype="int64")).reindex(t.index,fill_value=0).astype(int)
    t["species"]=species;t["Cfar"]=t.CC+t.CC2;t["C2_pct"]=100*t.CC2/t.Cfar.replace(0,np.nan)
    parts.append(t)
out=pd.concat(parts).reset_index()
out.to_csv(root/"fetal_dlk1_prenatal_species_counts.tsv.gz",sep="\t",index=False)
for threshold in [5,10,20]:
    print(threshold,out[(out.tissue=="liver")&(out.Cfar>=threshold)].groupby("species").C2_pct.agg(["count","median","min","max"]).to_string())
print(out.query("tissue=='liver'").groupby("species")[["DC","DC2","Dnear1","Dnear2","CC","CC2","Cnear1","Cnear2"]].sum())

