"""Classify captured bisulfite DNA fragments against reference and RNA-supported local alleles."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
def compatible(obs,allele,chem):
    return len(obs)==len(allele) and all(o==a or (a==chem[0] and o==chem[1]) for a,o in zip(allele,obs))
def report(hits,rna,meta):
    rna=rna[rna.min_q==20]
    candidates={}
    for target,g in rna.groupby("target"):
        ref,=g.ref.unique()
        supported=g.groupby("allele").gsm.nunique()
        candidates[target]={a for a,n in supported.items() if n>=2}|{ref}
    rows=[]
    for (gsm,run,read,target),g in hits[hits.min_q>=20].groupby(["gsm","run","read","target"]):
        options={a for r in g.itertuples() for a in candidates.get(target,()) if compatible(r.observed,a,r.genomic_conversion)}
        label=next(iter(options)) if len(options)==1 else "unresolved"
        rows.append(dict(gsm=gsm,run=run,read=read,target=target,allele=label))
    classified=pd.DataFrame(rows,columns=["gsm","run","read","target","allele"])
    counts=classified.groupby(["gsm","target","allele"]).size().rename("fragments").reset_index()
    return counts.merge(meta[["gsm","filename_group"]],on="gsm",validate="many_to_one")
if __name__=="__main__":
    d=pd.read_table(root/"fetal_limb_dnmt3b_target_dna_hits.tsv",keep_default_na=False)
    r=pd.read_table(root/"fetal_limb_dnmt3b_haplotype_counts.tsv",keep_default_na=False)
    m=pd.read_table(root/"fetal_limb_dnmt3b_target_dna_sources.tsv")
    summary=report(d,r,m)
    summary.to_csv(root/"fetal_limb_dnmt3b_dna_allele_counts.tsv",index=False,sep="\t")
    print(summary.to_string(index=False))
