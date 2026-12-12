from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import gzip
import pandas as pd
import requests

here=Path(__file__).resolve().parent
root=next(p for p in here.parents if (p/"metadata/files.tsv").is_file())
sources=root/"analysis/tissue_switches/all_switches_dec01/junction_source_samples.tsv"
meta=pd.read_table(root/"metadata/files.tsv")
stage=meta[meta.tissue.eq("heart") & meta.stage.eq("embryonic 14.5 days")]
def methylation(row):
    strands={}
    with gzip.open(root/row.relative_path,"rt") as file:
        for line in file:
            if not line.startswith("chr12\t"):
                continue
            fields=line.split()
            start=int(fields[1])
            if start>109459772:
                break
            if start-int(fields[5]=="-")==109459771:
                assert fields[5] not in strands
                strands[fields[5]]=(int(fields[9]),float(fields[10]))
    den=sum(n for n,v in strands.values())
    assert den>0
    return dict(assay="WGBS",biosample=row.biosample,source=row.file_accession,numerator=sum(n*v/100 for n,v in strands.values()),denominator=den)

def junctions():
    rna=stage[stage.measurement.eq("transcript quantifications")]
    samples=pd.read_table(sources).merge(rna[["file_accession","biosample"]],validate="many_to_one")
    assert len(samples)==4 and samples.biosample.nunique()==2
    dest=here/"lead_heart_E145_snaptron.tsv"
    if not dest.exists():
        r=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params=dict(regions="chr12:109459820-109460130",fields="chromosome,start,end,strand,samples",sids=",".join(map(str,samples.rail_id))),timeout=(10,45))
        r.raise_for_status()
        assert "samples" in r.text.splitlines()[0]
        dest.write_text(r.text,"utf8")
    rows=[]
    for entry in pd.read_table(dest).itertuples():
        if entry.chromosome=="chr12" and entry.start==109459893 and entry.strand=="+":
            for pair in str(entry.samples).strip(",").split(","):
                rail,reads=map(int,pair.split(":"))
                rows.append([rail,reads if entry.end==109460111 else 0,reads])
    x=pd.DataFrame(rows,columns=["rail_id","numerator","denominator"])
    x=samples.merge(x,on="rail_id",how="left").groupby("biosample")
    return [dict(assay="RNA",biosample=k,source=",".join(str(i) for i in sorted(v.rail_id.unique())),numerator=v.numerator.sum(),denominator=v.denominator.sum()) for k,v in x]

if __name__=="__main__":
    with ThreadPoolExecutor(3) as pool:
        result=pool.submit(junctions)
        cg=list(pool.map(methylation,stage[stage.context_or_mark.eq("CpG")].itertuples()))
        print(cg,flush=True)
        data=pd.DataFrame(cg+result.result())
    assert data.groupby("assay").size().eq(2).all() and data.denominator.gt(0).all()
    data["percent"]=100*data.numerator/data.denominator
    data.to_csv(here/"lead_heart_E145_specimens.tsv",sep="\t",index=False)
    print(data.to_string(index=False))
