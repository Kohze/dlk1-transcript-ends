"""Recover same-fragment protection calls at the five Dlk1 dyads in matched specimens."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
import sys
import pandas as pd

root = Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from wgbs_fragments import RemoteBam, fragment_calls

pairs = pd.read_table(root/"fetal_pair_cpg_matched.tsv").query("min_wgbs>=5 and min_donor>=5")
sites = sorted(map(int,pairs.site.unique()))
ids = set(pairs["first"]) | set(pairs.second)
manifest_path = root/"fetal_pair_cpg_fragment_sources.tsv"
if not manifest_path.exists():
    sources = [root.parent/"cpg_fragment_cache/bam_sources.tsv",
               root.parent/"col2a1_fragment_holdout/bam_sources.tsv",root/"trajectory_elmo2_fragment_manifest.tsv"]
    meta = pd.concat([pd.read_table(p) for p in sources])
    meta = meta.loc[meta.biosample.isin(ids),["biosample","tissue","age","bed","bam","url","size"]].drop_duplicates()
    assert set(meta.biosample)==ids and meta.biosample.is_unique
    meta.to_csv(manifest_path,sep="\t",index=False)
meta = pd.read_table(manifest_path)
cache = root/"dlk1_wgbs_slices"
cache.mkdir(exist_ok=True)
def extract(row):
    path = cache/(row.bam+".bam")
    if not path.exists():
        remote = RemoteBam(row.url,row.size)
        with closing(remote.session):
            blob = remote.slice("chr12",min(sites)-1,max(sites)+2)
        temp=path.with_suffix(".part")
        temp.write_bytes(blob)
        temp.replace(path)
    calls = fragment_calls(path.read_bytes(),"chr12",sites,by_strand=True)
    counts = Counter((strand,"".join(str(call.get(site,".")) for site in sites))
                     for strand,call in calls if call)
    print(row.bam,sum(counts.values()),flush=True)
    return [dict(biosample=row.biosample,strand=strand,sites=",".join(map(str,sites)),pattern=pattern,count=count)
            for (strand,pattern),count in sorted(counts.items())]
with ThreadPoolExecutor(8) as pool:
    patterns = pd.DataFrame([v for rows in pool.map(extract,meta.itertuples()) for v in rows])
assert set(patterns.biosample)==ids
patterns.to_csv(root/"fetal_pair_cpg_fragment_patterns.tsv",sep="\t",index=False)
