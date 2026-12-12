"""Compare complete sequenced liver splice chains with the deposited CLS and GENCODE models."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import pandas as pd
import pybigtools
import requests
from fetal_postnatal_chains import classify

root=Path(__file__).resolve().parent
prefix="https://hgdownload.soe.ucsc.edu/gbdb/mm10/clsLongReadRna/"
first,last=109453490,109460622
shared=((109453726,109454984),(109455048,109455492),(109455623,109458073),(109458215,109459606))
ends={"C":109460111,"C2":109460117}
rows=[]
def compare(track,name,exons):
    gaps=tuple((a[1],b[0]) for a,b in zip(exons,exons[1:]))
    for route,right in ends.items():
        if (109459892,right) not in gaps:
            continue
        rows.append(dict(track=track,model=name,route=route,complete_chain=gaps==shared+((109459892,right),),
                         start=exons[0][0],end=exons[-1][1],start_difference=exons[0][0]-first,
                         end_difference=exons[-1][1]-last))
sources=[]
liver_models=[]
with TemporaryDirectory() as tmp:
    for name in ("cls-models-EmbLiver","cls-models"):
        url=prefix+name+".bb"
        response=requests.get(url,timeout=120)
        response.raise_for_status()
        path=Path(tmp)/(name+".bb")
        path.write_bytes(response.content)
        with pybigtools.open(str(path)) as bb:
            records=list(bb.records("chr12",109452800,109463380))
        sources.append(dict(track=name,url=url,sha256=hashlib.sha256(response.content).hexdigest(),
                            region_models=len(records)))
        for start,end,model,_,strand,_,_,_,count,sizes,offsets,*extra in records:
            if strand!="+":continue
            blocks=[(start+i,start+i+n) for n,i in zip(map(int,sizes.strip(",").split(",")),
                                                        map(int,offsets.strip(",").split(",")))]
            assert len(blocks)==int(count) and blocks[-1][1]==end
            if name=="cls-models-EmbLiver":
                liver_models.append(dict(model=model,route=classify(blocks)["route"],
                    exons=",".join(f"{a}-{b}" for a,b in blocks)))
            n_before=len(rows)
            compare(name,model,blocks)
            for matched in rows[n_before:]:
                matched["source_labels"]=" ".join(extra[1:-2])
                matched["source_library_ids"]=extra[-2]
for r in pd.read_table(root/"fetal_postnatal_M39_models.tsv").itertuples():
    compare("GENCODE M39",r.transcript,[tuple(map(int,x.split("-"))) for x in r.exons.split(",")])
pd.DataFrame(liver_models).to_csv(root/"fetal_liver_cls_local_models.tsv",sep="\t",index=False)
pd.DataFrame(sources).to_csv(root/"fetal_liver_cls_catalog_sources.tsv",sep="\t",index=False)
out=pd.DataFrame(rows)
out.to_csv(root/"fetal_liver_cls_catalog_comparison.tsv",sep="\t",index=False)
print(out[out.complete_chain].groupby(["track","route"]).agg(models=("model","size"),nearest_end=("end_difference",lambda v:min(v,key=abs))))
print(out.query("complete_chain and start_difference==0 and end_difference==0"))
