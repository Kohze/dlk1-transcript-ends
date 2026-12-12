"""Audit prenatal mouse ENCODE poly(A) RNA against the local catalog and both DLK1 denominators."""
from pathlib import Path
import pandas as pd
import requests

here=Path(__file__).resolve().parent
root=next(p for p in here.parents if (p/"metadata/files.tsv").is_file())
base=root/"analysis/tissue_switches"
meta=pd.read_table(root/"metadata/files.tsv")
rna=meta[meta.stage.str.startswith("embryonic",na=False) & meta.quantifier.eq("RSEM") &
         meta.measurement.eq("transcript quantifications") & meta.assay.eq("polyA plus RNA-seq")].copy()
assert rna.biosample.is_unique and rna.file_accession.is_unique
old=pd.read_table(base/"dlk1_encode_junctions.tsv.gz")
missing=rna[~rna.biosample.isin(old.biosample)]
mapping=pd.concat([pd.read_table(base/"daily_buffering_e145_runs.tsv"),pd.read_table(here/"dlk1_whole_day_run_mapping.tsv")])
runs=mapping[mapping.biosample.isin(missing.biosample)][["run","rail_id","biosample"]].drop_duplicates()
assert set(runs.biosample)==set(missing.biosample) and runs.rail_id.is_unique and runs.rail_id.notna().all()
raw=here/"dlk1_missing_junctions_snaptron.tsv"
if not raw.exists():
    r=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params=dict(regions="chr12:109459820-109460130",fields="chromosome,start,end,strand,samples",sids=",".join(map(str,runs.rail_id.astype(int)))),timeout=60)
    r.raise_for_status()
    assert "samples" in r.text.splitlines()[0]
    raw.write_text(r.text,"utf8")
rows=[]
for j in pd.read_table(raw).itertuples():
    if j.strand=="+" and j.chromosome=="chr12" and j.start in [109459893,109459833]:
        for pair in j.samples.strip(",").split(","):
            rail,count=map(int,pair.split(":"))
            rows.append([rail,j.start,j.end,count])
new=pd.DataFrame(rows,columns=["rail_id","intron_start1","intron_end1","reads"]).merge(runs,on="rail_id",validate="many_to_one")
both=pd.concat([old,new],ignore_index=True)
out=rna[["file_accession","biosample","tissue","stage","strain","experiment","biological_replicate"]].set_index("biosample")
out["age"]=out.stage.str.extract(r"(\d+(?:\.\d+)?)",expand=False).astype(float)
out["original_panel"]=out.index.isin(old.biosample)
for name,start in [("C",109459893),("D",109459833)]:
    for suffix,end in [("_042",109460042),("_045",109460045),("",109460111),("2",109460117)]:
        members=both[(both.intron_start1==start)&(both.intron_end1==end)]
        out[name+suffix]=members.groupby("biosample").reads.sum().reindex(out.index,fill_value=0)
    out[name+"_far"]=out[name]+out[name+"2"]
    out[name+"_total"]=out[name+"_far"]+out[name+"_042"]+out[name+"_045"]
out["junction_pct"]=100*out.C2/out.C_far
rsem=pd.read_table(base/"dlk1_rsem_forms.tsv").set_index("file_accession")
out["M21_pct"]=out.file_accession.map(100*rsem.C2/(rsem.C2+rsem.C))
out["lead_eligible"]=out.C_far.ge(20)&out.M21_pct.notna()
out["pair_delta"]=100*(out.D_far/out.D_total-out.C_far/out.C_total)
out["second_eligible"]=out.D_total.ge(20)&out.C_total.ge(20)
out.to_csv(here/"dlk1_prenatal_inventory_audit.tsv",sep="\t")
a=out.query("lead_eligible")
b=out.query("second_eligible and tissue=='liver'")
print("Eligible by old status",a.groupby("original_panel").size().to_dict(),"opposite",((a.junction_pct>50)&(a.M21_pct<50)).sum(),a[["junction_pct","M21_pct"]].median().to_dict())
print(out[~out.original_panel][["tissue","age","strain","C_far","junction_pct","M21_pct","D_total","C_total","pair_delta"]].round(2).to_string())
print("Liver",b.groupby("original_panel").size().to_dict(),b.pair_delta.min(),b.pair_delta.median())
