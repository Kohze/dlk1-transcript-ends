"""Count independently aligned Rtl1 leader splice junctions ending at the M21 coding exon."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from sorted_cortex_splicing import study_junctions

def extract(study):
    libs,edges,mat=study_junctions(study,allow_shared_sample=True)
    loc=edges.to_frame(index=False)
    junctions=[]
    for feature,start in [("coding",109595489),("upstream_exon",109603247)]:
        m=loc[(loc.chromosome=="chr12")&(loc.strand=="-")&(loc.start==start)&(loc.end>start)]
        if m.empty:continue
        counts=pd.DataFrame(mat[m.index].toarray().T,columns=m.end,index=libs.index)
        long=libs.join(counts).melt(id_vars=list(libs.columns),var_name="donor1",value_name="reads")
        junctions.append(long.assign(acceptor1=start,feature=feature))
    return pd.concat(junctions).groupby(["study","sample_acc","sample_title","feature","acceptor1","donor1"],as_index=False).reads.sum()
with ThreadPoolExecutor(2) as ex:
    r=pd.concat(ex.map(extract,["SRP045440","SRP201807"]))
r.to_csv(root/"fetal_dahlet_rtl1_independent_junctions.tsv",sep="\t",index=False)
print(r.pivot_table(index=["study","sample_title"],columns="donor1",values="reads",aggfunc="sum").to_string())

