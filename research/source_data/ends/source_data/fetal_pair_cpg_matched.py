"""Within-stage matched Dlk1 donor-pair contrasts at position-selected CpGs."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
cpg = pd.read_table(root/"fetal_region_cpg_specimens.tsv.gz")
rna = pd.read_table(root/"fetal_pair_usage_tissues.tsv").query("cohort=='encode'")
# Nearest catalogued cytosine to each archived junction boundary. Coordinates
# follow the source tables. Both members of each acceptor pair select one dyad.
positions = sorted(cpg.reference_C.unique())
sites = {min(positions, key=lambda x: abs(x-boundary)) for boundary in
         (109459833,109459893,109460042,109460045,109460111,109460117)}
sites.add(109459771)  # Previous nomination for C usage, a distinct RNA endpoint.
linked = cpg[cpg.reference_C.isin(sites)].rename(columns={"biosample":"specimen","age":"day"}).merge(
    rna, on=["specimen","tissue","day"],validate="many_to_one")
assert not linked.duplicated(["specimen","reference_C"]).any()
rows = []
for (site,tissue,day),g in linked.groupby(["reference_C","tissue","day"]):
    if len(g)!=2:
        continue
    a,b = list(g.sort_values("specimen").itertuples())
    rows.append(dict(site=site,tissue=tissue,day=day,first=a.specimen,second=b.specimen,
                     min_wgbs=min(a.depth,b.depth), min_donor=min(a.D_total,a.C_total,b.D_total,b.C_total),
                     delta_protection=b.methylation-a.methylation,delta_gap=b.gap_pp-a.gap_pp))
pairs=pd.DataFrame(rows)
pairs.to_csv(root/"fetal_pair_cpg_matched.tsv",sep="\t",index=False)
for depth in [1,5,10,20]:
    subset=pairs[(pairs.min_wgbs>=5)&(pairs.min_donor>=depth)].copy()
    subset["product"]=subset.delta_gap*subset.delta_protection
    print("minimum donor depth",depth)
    print(subset.groupby("site").product.agg(n="count",positive=lambda x:(x>0).sum(),negative=lambda x:(x<0).sum()))
    print(subset.drop_duplicates(["tissue","day"]).tissue.value_counts().to_dict())

# Simultaneously swap RNA labels within each tissue-day pair. A common swap
# for all CpGs preserves the dependence among their protection measurements.
from itertools import product
primary=pairs[(pairs.min_wgbs>=5)&(pairs.min_donor>=5)].copy()
primary["direction"]=np.sign(primary.delta_protection*primary.delta_gap)
matrix=primary.pivot(index=["tissue","day"],columns="site",values="direction")
assert matrix.notna().all().all() and len(matrix)==13
swaps=np.array(list(product([-1,1],repeat=len(matrix))))
null=np.abs(swaps@matrix.to_numpy()).max(axis=1)
observed=np.abs(matrix.sum()).max()
print("maximum absolute sign imbalance",observed,"exact familywise P",np.mean(null>=observed))
