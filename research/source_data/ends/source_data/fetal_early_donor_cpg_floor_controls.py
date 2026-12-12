"""Audit floor effects, shared acceptors and low read depth in the E8.5 donor-boundary comparison."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
root=Path(__file__).resolve().parent
a=pd.read_table(root/"fetal_early_donor_cpg_usage.tsv.gz")
a["pooled_share"]=a.target_pooled/(a.target_pooled+a.others_pooled)
a["absolute_methyl_change"]=a.methyl_delta.abs()
a["methyl_average"]=(a.methyl_ko+a.methyl_wt)/2
rows=[]
for depth in (3,5,10):
    base=a.query("min_depth>=@depth and target_pooled>=5 and others_pooled>=5").copy()
    for name,q in [("all",base),("usage_5_95",base[base.pooled_share.between(.05,.95)]),
                   ("methyl_change_10pp",base[base.absolute_methyl_change>=.1]),
                   ("both",base[base.pooled_share.between(.05,.95)&(base.absolute_methyl_change>=.1)])]:
        for dedup in (False,True):
            # Strongest balanced support, then minimum depth and coordinate, without using genotype.
            if dedup:
                q=q.assign(least=np.minimum(q.target_pooled,q.others_pooled)).sort_values(["least","min_depth","pos"],ascending=[False,False,True]).drop_duplicates(["chrom","strand","acceptor"])
            f=q.query("chrom=='chr12' and pos==109459830")
            loss=q[q.methyl_delta<=-.2]
            rows.append(dict(depth=depth,group=name,one_per_acceptor=dedup,n=len(q),rho=spearmanr(q.methyl_delta,q.usage_delta).statistic if len(q)>=3 else np.nan,
                             large_losses=len(loss),usage_down=sum(loss.usage_delta<0),usage_up=sum(loss.usage_delta>0),
                             Dlk1_included=len(f),Dlk1_decrease_rank_among_large_losses=(1+sum(loss.usage_delta<f.usage_delta.iloc[0])) if len(f) else np.nan))
out=pd.DataFrame(rows)
out.to_csv(root/"fetal_early_donor_cpg_floor_controls.tsv",sep="\t",index=False)
print(out.query("depth==3").round(3).to_string(index=False))
