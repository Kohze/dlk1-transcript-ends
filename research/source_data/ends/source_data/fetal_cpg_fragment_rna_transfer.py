"""Transfer the within-stage RNA/co-protection direction to additional biospecimens."""
from fractions import Fraction
from pathlib import Path
import pandas as pd
from scipy.stats import binomtest

root=Path(__file__).resolve().parent
first=pd.read_table(root/"fetal_pair_cpg_local_counts.tsv").query("a==109460047 and b==109460107")
other=pd.read_table(root/"fetal_acceptor_cpg_holdout_counts.tsv")
assert not set(first.biosample)&set(other.biosample)
rna=pd.read_table(root/"fetal_pair_usage_tissues.tsv").query("cohort=='encode'").set_index("specimen")
def excess(n):
    total=sum(n)
    return Fraction(n[3],total)-Fraction((n[2]+n[3])*(n[1]+n[3]),total**2)
rows=[]
for panel,data in [("original",first),("additional",other)]:
    for specimen,g in data.groupby("biosample"):
        if specimen not in rna.index:
            continue
        r=rna.loc[specimen]
        if min(r.C_total,r.D_total)==0:
            continue
        counts=g[["n00","n01","n10","n11"]]
        pooled=list(map(int,counts.sum()))
        depth=sum(pooled)
        if depth<5:
            continue
        stratified=sum(sum(n)*excess(n) for n in counts.itertuples(index=False,name=None) if sum(n))/depth
        gap=Fraction(int(r.D_far),int(r.D_total))-Fraction(int(r.C_far),int(r.C_total))
        rows.append(dict(panel=panel,specimen=specimen,tissue=r.tissue,day=r.day,
                         dna=depth,rna=min(r.C_total,r.D_total),gap=gap,excess=excess(pooled),
                         stratified=stratified,double=Fraction(pooled[3],depth)))
records=[]
for (panel,tissue,day),g in pd.DataFrame(rows).groupby(["panel","tissue","day"]):
    if len(g)!=2: continue
    a,b=list(g.sort_values("specimen").itertuples())
    for name in ["excess","double","stratified"]:
        delta=getattr(b,name)-getattr(a,name)
        product=delta*(b.gap-a.gap)
        records.append(dict(panel=panel,tissue=tissue,day=day,first=a.specimen,second=b.specimen,
                            dna_min=min(a.dna,b.dna),rna_min=min(a.rna,b.rna),measure=name,
                            dna_delta=float(delta),rna_gap_delta=float(b.gap-a.gap),
                            direction=int(product>0)-int(product<0)))
pairs=pd.DataFrame(records)
pairs.to_csv(root/"fetal_cpg_fragment_rna_transfer.tsv",sep="\t",index=False)
for (panel,name),g in pairs.groupby(["panel","measure"]):
    for cutoff in [1,3,5]:
        d=g[g.rna_min>=cutoff].direction
        if d.empty:continue
        pos=d.gt(0).sum()
        neg=d.lt(0).sum()
        print(panel,name,cutoff,len(d),pos,neg,"p",binomtest(pos,pos+neg).pvalue if pos+neg else 1)
print(pairs.query("measure=='excess' and panel=='additional'").groupby("tissue").direction.agg(["size","sum"]))
