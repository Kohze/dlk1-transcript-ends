"""Verify read-identifier nesting, quantify mate overlap, and reconcile all eight forelimb FASTQ libraries."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
def run():
    meta=pd.read_table(root/"fetal_limb_rna_sources.tsv")
    hits=pd.read_table(root/"fetal_limb_rna_hits.tsv.gz",dtype={"acceptor":str})
    assert hits["read"].str.match(r"^SRR[0-9]+\.[0-9]+$").all()
    assert (hits["read"].str.split(".").str[0]==hits.run).all()
    unique=["run","mate","read","donor","acceptor"]
    s12=hits[hits.overhang==12].set_index(unique).index
    s15=hits[hits.overhang==15].set_index(unique).index
    assert s15.is_unique and s12.is_unique and not len(s15.difference(s12))
    count=pd.read_table(root/"fetal_limb_rna_junction_counts.tsv")
    output=[]
    for (run,k),g in hits.groupby(["run","overhang"]):
        spot=g.drop_duplicates(["read","donor","acceptor"])
        ambiguous=spot["read"].duplicated(keep=False)
        use=spot[~ambiguous]
        n=count.query("run==@run and mate==0 and overhang==@k").iloc[0]
        assert len(use)==int(n.D_total+n.C_total)
        reads=g.groupby("read").mate.nunique()
        source=meta.query("run==@run")
        output.append(dict(run=run,overhang=k,compressed_bytes=source["size"].sum(),files=len(source),
                           candidate_spots=len(reads),both_mates=(reads==2).sum(),conflicting_spots=spot[ambiguous]["read"].nunique(),
                           accepted_spots=len(use)))
    df=pd.DataFrame(output)
    assert len(df)==16
    df.to_csv(root/"fetal_limb_rna_capture_audit.tsv",sep="\t",index=False)
    print(df.groupby("overhang")[["compressed_bytes","files","candidate_spots","both_mates","conflicting_spots","accepted_spots"]].sum())
if __name__=="__main__":run()
