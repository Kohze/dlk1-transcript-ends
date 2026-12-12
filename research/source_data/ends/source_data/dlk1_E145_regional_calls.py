"""Read the same set of reference CpGs in the seven restored ENCODE stages."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip,re
import pandas as pd
from lead_heart_E145 import meta,root
here=Path(__file__).resolve().parent
arch=pd.read_table(here/"fetal_region_cpg_specimens.tsv.gz")
sites=arch[["reference_C","island"]].drop_duplicates().set_index("reference_C").island.to_dict()
dna=pd.read_table(here/"dlk1_E145_added_fixed_specimens.tsv").dropna(subset=["methylation"])
samples=meta[meta.biosample.isin(dna.biosample)&meta.context_or_mark.eq("CpG")]
pattern=re.compile(rb"^chr12\t109(?:459|460)\d{3}\t[^\n]*",re.M)
def extract(row):
    rows=[]
    with gzip.open(root/row.relative_path,"rb") as f:
        while lines:=f.readlines(4*1024*1024):
            for hit in pattern.finditer(b"".join(lines)):
                fields=hit[0].split()
                pos=int(fields[1])-int(fields[5]==b"-")
                if pos in sites:
                    n=int(fields[9])
                    rows.append((pos,n,n*float(fields[10])))
            last=lines[-1].split(b"\t",3)
            if last[0]==b"chr12" and int(last[1])>max(sites)+1:break
    z=pd.DataFrame(rows,columns=["reference_C","depth","weighted"]).groupby("reference_C").sum().reindex(list(sites))
    return z.assign(methylation=z.weighted/z.depth,island=z.index.map(sites),biosample=row.biosample,tissue=row.tissue,age=14.5).drop(columns="weighted").reset_index()
with ThreadPoolExecutor(5) as pool:
    added=pd.concat(pool.map(extract,samples.itertuples()),ignore_index=True)
assert added.biosample.nunique()==14
added.to_csv(here/"dlk1_E145_regional_calls.tsv",sep="\t",index=False)
