"""Compare group-level methylation and nearby alternative donor usage at the exact exon-end CpG at E8.5."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import io
import sys
import requests
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions
meta,index,mat=study_junctions("SRP045440")
ko=meta.sample_title.str.contains("3BKO").to_numpy()
assert ko.sum()==3 and len(ko)==6
e=index.to_frame(index=False).copy()
e["donor"]=np.where(e.strand=="+",e.start,e.end)
e["acceptor"]=np.where(e.strand=="+",e.end,e.start)
e["pooled"]=mat.sum(axis=1).A1
e=e[(e.pooled>0)&e.strand.isin(["+","-"])&e.chromosome.isin(["chr"+str(i) for i in range(1,20)])]
groups=e.groupby(["chromosome","strand","acceptor"],sort=False)
options={}
for (chrom,strand,acceptor),g in e[groups.pooled.transform("size")>1].groupby(["chromosome","strand","acceptor"],sort=False):
    for r in g.itertuples():
        near=g[(abs(g.donor-r.donor).between(3,250))]
        if near.empty:continue
        support=r.pooled+near.pooled.sum()
        key=(chrom,strand,r.donor)
        if key in options and support<=options[key][0]:continue
        options[key]=(support,acceptor,r.Index,near.index.to_numpy())
methyl=pd.read_table(root/"fetal_auclair_embryo_dmr.tsv").drop_duplicates("gsm").query("group in ['WT','3BKO']")
want={(ch,int(d-3 if sign=="+" else d)) for ch,sign,d in options}
def read(r):
    response=requests.get(r.url,timeout=100)
    response.raise_for_status()
    df=pd.read_table(io.BytesIO(response.content),compression="gzip",header=None,comment="#",names=["chrom","pos","end","feature","v"],low_memory=False)
    df=df[df.chrom.isin(e.chromosome.unique())&df.feature.eq("CG")].copy()
    df.pos=pd.to_numeric(df.pos)
    df.v=pd.to_numeric(df.v)
    s=df.set_index(["chrom","pos"]).v
    return s[s.index.isin(want)].rename(r.gsm)
with ThreadPoolExecutor(5) as pool:
    sites=pd.concat(list(pool.map(read,methyl.itertuples())),axis=1,join="inner")
wt_ids=methyl.query("group=='WT'").gsm.tolist()
ko_ids=methyl.query("group=='3BKO'").gsm.tolist()
rows=[]
for (chrom,strand,donor),(support,acceptor,ix,other) in options.items():
    pos=donor-3 if strand=="+" else donor
    if (chrom,pos) not in sites.index:continue
    values=sites.loc[(chrom,pos)]
    counts=mat[ix].toarray().ravel()
    total=counts+mat[other].sum(axis=0).A1
    fraction=np.divide(counts,total,out=np.full(len(total),np.nan),where=total>0)
    obs=dict(chrom=chrom,strand=strand,donor=donor,pos=pos,acceptor=acceptor,competitors=len(other),
             min_depth=total.min(),target_pooled=counts.sum(),others_pooled=total.sum()-counts.sum(),
             methyl_wt=values[wt_ids].mean(),methyl_ko=values[ko_ids].mean(),
             usage_wt=fraction[~ko].mean(),usage_ko=fraction[ko].mean())
    obs.update({r:values[r] for r in wt_ids+ko_ids})
    for s,t,n in zip(meta.sample_acc,counts,total):obs[s+"_target"]=t;obs[s+"_total"]=n
    rows.append(obs)
out=pd.DataFrame(rows)
out["methyl_delta"]=out.methyl_ko-out.methyl_wt
out["usage_delta"]=out.usage_ko-out.usage_wt
out.to_csv(root/"fetal_early_donor_cpg_usage.tsv.gz",sep="\t",index=False)
results=[]
for depth in [3,5,10,20]:
    for support in [1,5,10]:
        q=out.query("min_depth>=@depth and target_pooled>=@support and others_pooled>=@support")
        if len(q)<3:continue
        rho=spearmanr(q.methyl_delta,q.usage_delta).statistic
        qloss=q[q.methyl_delta<=-.2]
        results.append(dict(depth=depth,support=support,n=len(q),rho=rho,loss_ge20=len(qloss),
                            usage_down=sum(qloss.usage_delta<0),usage_up=sum(qloss.usage_delta>0)))
res=pd.DataFrame(results)
res.to_csv(root/"fetal_early_donor_cpg_sensitivity.tsv",sep="\t",index=False)
print(res.round(3).to_string(index=False))
print(out.query("chrom=='chr12' and pos==109459830").iloc[:,:15].to_string(index=False))
