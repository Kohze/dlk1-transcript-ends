from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
from lead_heart_E145 import methylation,meta
here=Path(__file__).resolve().parent
r=pd.read_table(here/"dlk1_prenatal_inventory_audit.tsv")
samples=meta[meta.context_or_mark.eq("CpG")&meta.stage.eq("embryonic 14.5 days")&meta.assembly.eq("mm10")]
with ThreadPoolExecutor(5) as pool:
    w=pd.DataFrame(pool.map(methylation,samples.itertuples()))
w=w.merge(samples[["tissue","biosample"]],validate="one_to_one")
w["percent"]=100*w.numerator/w.denominator
w.to_csv(here/"dlk1_E145_cpg_audit.tsv",sep="\t",index=False)
print(w.groupby("tissue").percent.mean().round(2))
