"""Count read-level ambiguity of Dlk1 splice identity at exact aligned endpoint pairs."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
data=pd.read_table(root/"fetal_liver_cls_full_chain_reads.tsv")
assert not data.duplicated(["platform","read"]).any()
rows=[]
for selection,reads in [("all C/C2 calls",data),("matched chain",data[data.same_boundaries_and_chain]),("exact sequence and tail",data[data.exact_transcript_and_tail])]:
    for platform,g in reads.groupby("platform"):
        edges=g.groupby(["start","end","route"]).size().unstack(fill_value=0)
        mixed=edges.min(axis=1)>0
        rows.append([selection,platform,len(g),len(edges),mixed.sum(),edges[mixed].sum().sum(),edges.min(axis=1).sum()])
out=pd.DataFrame(rows,columns="selection platform reads endpoint_pairs mixed_pairs reads_in_mixed_pairs minimum_errors".split())
out.to_csv(root/"fetal_liver_endpoint_ambiguity.tsv",sep="\t",index=False)
print(out.to_string(index=False))
