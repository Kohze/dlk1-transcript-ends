"""Compare published E8.5 whole-embryo RNA measurements with same-study Dlk1 splice junctions."""
import io
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import requests

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions

source="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60334/suppl/GSE60334_RNASeq_processed_data.txt.gz"
data=requests.get(source,timeout=60)
data.raise_for_status()
genes=["Dlk1","Meg3","Rian","Mirg","Rtl1","Dio3","Dio3os"]
table=pd.read_table(io.BytesIO(data.content),compression="gzip").set_index("Gene_ID").reindex(genes)
table.dropna(axis=1,how="all").to_csv(root/"fetal_auclair_embryo_domain_rna.tsv",sep="\t")
meta,edges,matrix=study_junctions("SRP045440")
assert meta.sample_title.nunique()==6 and meta.sample_acc.nunique()==6
out=meta.copy()
for donor,start in [("D",109459833),("C",109459893)]:
    group=(edges.get_level_values("chromosome")=="chr12")&(edges.get_level_values("strand")=="+")&(edges.get_level_values("start")==start)
    out[donor+"_all"]=matrix[group].sum(axis=0).A1
    for end in [109460042,109460045,109460111,109460117]:
        ix=group&(edges.get_level_values("end")==end)
        out[donor+str(end)[-3:]]=matrix[ix].sum(axis=0).A1
    far=out[donor+"111"]+out[donor+"117"]
    out[donor+"_117_within_far_pct"]=100*out[donor+"117"]/far.replace(0,np.nan)
    out[donor+"_far_all_pct"]=100*far/out[donor+"_all"].replace(0,np.nan)
out.to_csv(root/"fetal_auclair_embryo_junctions.tsv",sep="\t",index=False)
print(out.to_string(index=False))
