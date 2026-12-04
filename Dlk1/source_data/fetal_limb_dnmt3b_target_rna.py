"""Compare base-level RNA coverage around the two published Dnmt3b target intervals in all 18 limbs."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import fsspec
import pybigtools
root=Path(__file__).resolve().parent
targets=pd.read_table(root/"fetal_limb_dnmt3b_target_positions.tsv")
exons=pd.read_table(root/"fetal_limb_rna_exons.tsv").query("gene=='Dnmt3b'")
sources=pd.read_table(root/"fetal_limb_other_perturbations.tsv").query("gene=='Dnmt3b'")
def one(r):
    out=[]
    with fsspec.open(r.url,"rb",block_size=131072).open() as stream, pybigtools.open(stream) as bw:
        for t in targets.itertuples():
            e=exons[(exons.start<=t.start)&(exons.end>=t.end)].iloc[0]
            vals=np.nan_to_num(bw.values("chr2",int(e.start),int(e.end)),nan=0.)
            for p,v in enumerate(vals,int(e.start)):
                out.append(dict(gsm=r.gsm,group=r.group,target=t.target,pos0=p,inside=t.start<=p<t.end,coverage=v))
    return out
with ThreadPoolExecutor(8) as ex:out=pd.DataFrame(v for rows in ex.map(one,sources.itertuples()) for v in rows)
out.to_csv(root/"fetal_limb_dnmt3b_target_rna.tsv.gz",sep="\t",index=False)
w=out.groupby(["gsm","group","target","inside"]).coverage.mean().unstack()
w["target_rest_ratio"]=w[True]/w[False]
print(w.target_rest_ratio.unstack().round(3).to_string())
