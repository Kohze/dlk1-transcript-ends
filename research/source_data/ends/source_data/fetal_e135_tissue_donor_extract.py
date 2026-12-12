"""Extract plus-strand Dlk1 donor junctions intersecting the donor coordinate."""
from io import StringIO
from pathlib import Path
import pandas as pd
import requests
import argparse

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--prenatal",action="store_true")
stem="fetal_prenatal_tissue_donor" if parser.parse_args().prenatal else "fetal_e135_tissue_donor"
runs=pd.read_table(root/(stem+"_runs.tsv"))
assert runs.rail_id.is_unique
res=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params={
    "regions":"chr12:109459893-109459894","fields":"chromosome,start,end,strand,samples",
    "sids":",".join(runs.rail_id.astype(str))},timeout=90)
res.raise_for_status()
raw=pd.read_table(StringIO(res.text)).query("chromosome=='chr12' and start==109459893 and strand=='+'")
rows=[]
for r in raw.itertuples():
    calls=dict(tuple(map(int,x.split(":"))) for x in r.samples.strip(",").split(","))
    reads=runs.rail_id.map(calls).fillna(0).astype(int)
    if reads.sum():
        rows.append(runs.assign(acceptor=r.end,reads=reads))
out=pd.concat(rows)
assert {109460111,109460117} <= set(out.acceptor)
out.to_csv(root/(stem+"_reads.tsv"),sep="\t",index=False)
