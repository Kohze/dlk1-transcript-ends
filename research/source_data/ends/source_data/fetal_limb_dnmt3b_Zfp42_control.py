"""Use the study's Zfp42 positive control to evaluate the conflicting sample labels."""
from pathlib import Path
import pandas as pd
import fsspec
import pybigtools

root=Path(__file__).resolve().parent
samples=pd.read_table(root/"fetal_limb_dnmt3b_tracks.tsv").query("study=='GSE185765'").drop_duplicates("gsm")
# GENCODE M21 Zfp42, negative strand, gene end0 43306980.
tss=43306979
rows=[]
for r in samples.itertuples():
    with fsspec.open(r.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as track:
        for a,b,v in track.records("chr8",tss-500,tss+501):
            if tss-500<=a<=tss+500:
                rows.append(dict(gsm=r.gsm,pos0=a,value=v))
d=pd.DataFrame(rows).pivot(index="pos0",columns="gsm",values="value").dropna()
d.to_csv(root/"fetal_limb_dnmt3b_Zfp42_control.tsv",sep="\t")
print(len(d),d.mean().to_dict())
