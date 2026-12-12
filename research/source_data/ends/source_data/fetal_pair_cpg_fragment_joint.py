"""Same-fragment co-protection at the Dlk1 near- and far-acceptor CpGs."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
patterns=pd.read_table(root/"fetal_pair_cpg_fragment_patterns.tsv",dtype={"pattern":str})
sites=list(map(int,patterns.sites.iloc[0].split(",")))
a,b=(sites.index(s) for s in [109460047,109460107])
rows=[]
for specimen,g in patterns.groupby("biosample"):
    states=g.pattern.str[a]+g.pattern.str[b]
    counts=g.groupby(states)["count"].sum().reindex(["00","01","10","11"],fill_value=0)
    n=counts.sum()
    if n==0:
        rows.append(dict(specimen=specimen,depth=0))
        continue
    f=counts/n
    expected=(f["10"]+f["11"])*(f["01"]+f["11"])
    rows.append(dict(specimen=specimen,depth=n,**counts.to_dict(),double=f["11"],
                     expected=expected,excess=f["11"]-expected))
out=pd.DataFrame(rows).set_index("specimen")
out.to_csv(root/"fetal_pair_cpg_fragment_joint.tsv",sep="\t")
pairs=pd.read_table(root/"fetal_pair_cpg_matched.tsv").query("min_wgbs>=5 and min_donor>=5 and site==109460107").copy()
for col in ["depth","double","excess"]:
    pairs["first_"+col]=pairs["first"].map(out[col])
    pairs["second_"+col]=pairs.second.map(out[col])
for depth in [1,5,10]:
    eligible=pairs[(pairs.first_depth>=depth)&(pairs.second_depth>=depth)]
    print("depth",depth,"pairs",len(eligible))
    for col in ["double","excess"]:
        delta=eligible["second_"+col]-eligible["first_"+col]
        signs=np.sign(delta*eligible.delta_gap)
        print(col,"positive",(signs>0).sum(),"negative",(signs<0).sum(),"tied",(signs==0).sum())
print(out.depth.describe())
print("positive excess",out.excess.gt(1e-12).sum(),"negative",out.excess.lt(-1e-12).sum())
pairs.to_csv(root/"fetal_pair_cpg_fragment_comparisons.tsv",sep="\t",index=False)

from scipy.stats import hypergeom,binomtest
from fractions import Fraction
for columns in [["biosample"],["biosample","strand"]]:
    null=np.array([1.])
    observed=0
    fragments=0
    for _,g in patterns.groupby(columns):
        states=g.pattern.str[a]+g.pattern.str[b]
        c=g.groupby(states)["count"].sum().reindex(["00","01","10","11"],fill_value=0)
        n=c.sum()
        if n==0: continue
        near=c["10"]+c["11"]
        far=c["01"]+c["11"]
        null=np.convolve(null,hypergeom.pmf(np.arange(min(near,far)+1),n,near,far))
        observed+=c["11"]
        fragments+=n
    print(columns,fragments,observed,null@np.arange(len(null)),min(1,2*null[observed:].sum()))
    assert np.isclose(null.sum(),1)
def exact_excess(r):
    n=int(r.depth)
    return Fraction(int(r["11"]),n)-Fraction(int(r["11"]+r["10"])*int(r["11"]+r["01"]),n*n)
eligible=pairs.query("first_depth>=5 and second_depth>=5")
votes=[np.sign(float(exact_excess(out.loc[r.second])-exact_excess(out.loc[r.first]))*r.delta_gap) for r in eligible.itertuples()]
print("exact direction counts",votes.count(1),votes.count(-1),binomtest(votes.count(1),votes.count(1)+votes.count(-1)).pvalue)
