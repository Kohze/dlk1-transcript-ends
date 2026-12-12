"""Rank binned donor effects among observed embryo geometries after an exact sequence ambiguity check."""
from pathlib import Path
import sys
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions
c=pd.read_table(root/"fetal_embryo_donor_acceptor_geometry.tsv",dtype={"near":str,"far":str})
s=pd.read_table(root/"fetal_embryo_donor_geometry_specificity.tsv",keep_default_na=False)
meta,idx,mat=study_junctions("SRP201807",allow_shared_sample=True)
key=["chrom","strand","donor","acceptor"]
unique=s[key].drop_duplicates()
unique["ordinal"]=idx.get_indexer([(ch,min(d,a),max(d,a),st) for ch,st,d,a in unique.itertuples(index=False,name=None)])
tot=mat.sum(axis=1).A1
unique["reads"]=[tot[i] if i>=0 else 0 for i in unique.ordinal]
s=s.merge(unique[key+["reads"]],validate="many_to_one")
s["other_gene"]=[bool(set(filter(None,rna.split(",")))-set(filter(None,genes.split(",")))) for rna,genes in zip(s.rna_genes,s.genes)]
s.to_csv(root/"fetal_embryo_donor_geometry_observed_edges.tsv.gz",sep="\t",index=False)
rows=[]
for row in c.itertuples(index=False):
    g=s[(s.chrom==row.chrom)&(s.strand==row.strand)&s.donor.isin([row.donor1,row.donor2])&s.acceptor.isin(list(map(int,(row.near+","+row.far).split(","))))&(s.reads>0)]
    metrics=row._asdict()
    for k,h in g.groupby("anchor"):
        metrics[f"ambiguous_edges_{k}"]=((h.genomic>0)|h.other_gene).sum()
    metrics["genes"]=",".join(sorted(set(g.genes)))
    rows.append(metrics)
o=pd.DataFrame(rows)
o.to_csv(root/"fetal_embryo_donor_geometry_rank.tsv",sep="\t",index=False)
for threshold,g in o.groupby("depth"):
    focus=g.query("donor1==109459833 and donor2==109459893").iloc[0].median_delta
    for label,q in [("all",g),("unique20",g[g.ambiguous_edges_20==0]),("all_specimens",g[g.n==9])]:
        print(threshold,label,len(q),int((q.median_delta>focus).sum()),int((q.median_delta<=0).sum()))
