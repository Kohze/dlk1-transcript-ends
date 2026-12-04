"""Measure recovery of nearby reference intervals using the same two-flank WGBS capture as the target edits."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import fetal_limb_dnmt3b_target_dna as core
from fetal_limb_dnmt3b_target_haplotypes import gaps,reference_sequence,rev
from fetal_limb_dnmt3b_dna_allele_counts import compatible
root=Path(__file__).resolve().parent
def run(mib):
    source_dir=core.cache
    if mib==4096 and (source_dir/"parallel").exists():source_dir=source_dir/"parallel"
    out=core.cache/f"depth_controls_{mib}MiB"
    out.mkdir(exist_ok=True)
    rules=[];reference={}
    for target,(a,b) in gaps.items():
        for offset in (-1600,-1200,-800,-400,-200,-100,100,200,400,800,1200,1600):
            left=reference_sequence("chr2",a+offset-19,a+offset).encode()
            right=reference_sequence("chr2",b+offset,b+offset+19).encode()
            key=f"{target}_{offset}"
            reference[key]=reference_sequence("chr2",a+offset,b+offset)
            for direction,x,y in [("+",left,right),("-",rev(right),rev(left))]:
                for chem in ["CT","GA"]:
                    pattern=core.converted(x,chem)+b"([ACGT]{0,60})"+core.converted(y,chem)
                    observed=chem if direction=="+" else ("GA" if chem=="CT" else "CT")
                    rules.append((key,direction,observed,pattern))
    # Keep outputs separate from target results. A hard link adds a name for each immutable prefix without copying it.
    import os
    meta=core.sources()
    for r in meta.itertuples():
        src=source_dir/(r.run_accession+"_1.prefix")
        if not (out/src.name).exists():os.link(src,out/src.name)
    core.cache=out
    pat=out/"controls.regex"
    pat.write_bytes(b"\n".join(r[-1] for r in rules)+b"\n")
    with ThreadPoolExecutor(4) as pool:
        result=pd.concat(list(pool.map(lambda r:core.scan(r,mib<<20,pat,rules,True),meta.itertuples())),ignore_index=True)
    result=result[result.min_q>=20].copy()
    keep=[compatible(r.observed,reference[r.target],r.genomic_conversion) for r in result.itertuples()]
    counts=result.loc[keep].drop_duplicates(["gsm","target","read"]).groupby(["gsm","target"]).size()
    grid=pd.MultiIndex.from_product([meta.gsm,reference.keys()],names=["gsm","target"])
    summary=counts.reindex(grid,fill_value=0).rename("compatible_fragments").reset_index()
    summary["mib"]=mib
    summary.to_csv(root/f"fetal_limb_dnmt3b_dna_depth_controls_{mib}MiB.tsv",sep="\t",index=False)
    print(summary.groupby("gsm").compatible_fragments.agg(["sum","max"]).to_string())
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mib",type=int,required=True)
    run(p.parse_args().mib)
