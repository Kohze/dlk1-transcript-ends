from pathlib import Path
import sys
import pandas as pd
p=Path(__file__).resolve().parent
from mm10_reader import reference_sequence
m=pd.read_table(p.parent/"fetal_postnatal_M39_models.tsv")[["transcript","route","exons"]]
extra=pd.read_table(p.parent/"fetal_liver_cls_local_models.tsv").query("route in ['C','C2']").rename(columns={"model":"transcript"})
base=p.parent if (p.parent/'dlk1_annotation.tsv').exists() else p.parent.parent
m21=pd.read_table(base/'dlk1_annotation.tsv').rename(columns={'transcript_id':'transcript','form':'route'})
m21['exons']=[','.join(f'{int(a)-1}-{b}' for e in exon.split(',') for a,b in [e.split('-')]) for exon in m21.exons1]
m21=m21[['transcript','route','exons']]
for label,model in [("M21",m21),("M21_plus6",pd.concat([m21,extra]).drop_duplicates(["route","exons"])),("M39",m),("M39_plus6",pd.concat([m,extra]).drop_duplicates(["route","exons"]))]:
    with (p/(label+".fa")).open("w",newline="\n") as f:
        for x in model.itertuples():
            seq="".join(reference_sequence("chr12",*map(int,e.split("-"))) for e in x.exons.split(","))
            f.write(">"+x.transcript+"\n"+seq+"\n")
    model.to_csv(p/(label+"_models.tsv"),sep="\t",index=False)
