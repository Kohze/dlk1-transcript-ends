"""Compare deposited profiles to accession-linked, independently processed raw WGBS."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import requests
import pandas as pd
from pyliftover import LiftOver

root=Path(__file__).resolve().parent
chain=root.parent/"reference_tables/mm10ToMm39.over.chain.gz"
if not chain.exists():
    chain=root/"mm10ToMm39.over.chain.gz"
    if not chain.exists():
        r=requests.get("https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz",timeout=60)
        r.raise_for_status()
        chain.write_bytes(r.content)
lift=LiftOver(str(chain))
tracks=pd.read_table(root/"fetal_limb_dnmt3b_tracks.tsv").query("study=='GSE185765'")
def profile(gsm):
    r=requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",params=dict(acc=gsm,targ="self",form="text",view="full"),timeout=45)
    r.raise_for_status()
    srx=re.search(r"!Sample_relation = SRA: .*?(SRX\d+)",r.text)[1]
    positions={}
    for site in tracks.pos0.unique():
        hit,=lift.convert_coordinate("chr12",int(site))
        assert hit[0]=="chr12" and hit[2]=="+"
        positions[hit[1]]=site
    track=f"SRP341070_{srx}_sym"
    r=requests.get("https://api.genome.ucsc.edu/getData/track",params=dict(hubUrl="http://smithlab.usc.edu/trackdata/methylation/hub.txt",genome="mm39",track=track,chrom="chr12",start=min(positions),end=max(positions)+1),timeout=45)
    r.raise_for_status()
    return [dict(gsm=gsm,srx=srx,pos0=positions[v["start"]],mm39=v["start"],methbase=v["value"]) for v in r.json()[track] if v["start"] in positions]
with ThreadPoolExecutor(4) as pool:
    independent=pd.DataFrame([row for rows in pool.map(profile,tracks.gsm.unique()) for row in rows])
joined=tracks.merge(independent,on=["gsm","pos0"],validate="one_to_one")
joined.to_csv(root/"fetal_limb_dnmt3b_reprocessed.tsv",sep="\t",index=False)
print(joined[joined.pos0.isin([109460047,109460107])][["gsm","srx","pos0","value","methbase"]].to_string(index=False))
print((joined.value-joined.methbase).abs().groupby(joined.gsm).median())
