"""Independent fragment recount in the other ENCODE specimens with both CpGs measured."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import sys
import pandas as pd
import requests

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from wgbs_fragments import RemoteBam,fragment_calls
sites=[109460047,109460107]
target=pd.read_table(root/"fetal_acceptor_cpg_direction.tsv").query("not fragment_panel")
manifest=root/"fetal_acceptor_cpg_holdout_sources.tsv"
if not manifest.exists():
    files=[root.parent/"cpg_fragment_cache/bam_sources.tsv",root.parent/"col2a1_fragment_holdout/bam_sources.tsv",root/"trajectory_elmo2_fragment_manifest.tsv"]
    meta=pd.concat([pd.read_table(f) for f in files])
    columns=["biosample","bam","url","size"]
    meta=meta.loc[meta.biosample.isin(target.biosample),columns].drop_duplicates()
    beds=pd.read_table(root.parent/"all_switches_dec01/wgbs_manifest.tsv")
    def fetch(accession):
        url=f"https://www.encodeproject.org/files/{accession}/"
        response=requests.get(url,params={"format":"json"},timeout=30)
        response.raise_for_status()
        return response.json()
    extra=[]
    for specimen in set(target.biosample)-set(meta.biosample):
        bed=beds.loc[beds.biosample.eq(specimen),"file_accession"].item()
        parents=[fetch(link.split("/")[2]) for link in fetch(bed)["derived_from"] if link.startswith("/files/")]
        bam,=[record for record in parents if record["file_format"]=="bam" and record["assembly"]=="mm10"]
        extra.append([specimen,bam["accession"],bam["cloud_metadata"]["url"],bam["file_size"]])
    meta=pd.concat([meta,pd.DataFrame(extra,columns=columns)])
    assert set(meta.biosample)==set(target.biosample) and meta.biosample.is_unique
    meta.to_csv(manifest,sep="\t",index=False)
meta=pd.read_table(manifest)
cache=root/"dlk1_wgbs_slices"
cache.mkdir(exist_ok=True)
def one(row):
    path=cache/(row.bam+".bam")
    if not path.exists():
        remote=RemoteBam(row.url,row.size)
        with closing(remote.session):
            blob=remote.slice("chr12",sites[0]-1,sites[1]+2)
        tmp=path.with_suffix(".part")
        tmp.write_bytes(blob)
        tmp.replace(path)
    calls=fragment_calls(path.read_bytes(),"chr12",sites,by_strand=True)
    records=[]
    for strand in ("C","G"):
        states=[2*m[sites[0]]+m[sites[1]] for s,m in calls if s==strand and all(site in m for site in sites)]
        records.append([row.biosample,strand,*[states.count(i) for i in range(4)]])
    return records
with ThreadPoolExecutor(12) as pool:
    records=[v for specimen in pool.map(one,meta.itertuples()) for v in specimen]
out=pd.DataFrame(records,columns=["biosample","strand","n00","n01","n10","n11"])
out.to_csv(root/"fetal_acceptor_cpg_holdout_counts.tsv",sep="\t",index=False)
print(out.groupby("strand")[["n00","n01","n10","n11"]].sum())
