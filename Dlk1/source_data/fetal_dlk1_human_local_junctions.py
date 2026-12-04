"""Extract all junctions overlapping the human DLK1 splice cluster in ERP109002, including alternative coordinates."""
from pathlib import Path
import tempfile
import gzip
import subprocess
import io
import requests
import pandas as pd
import numpy as np
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
study="ERP109002"
base=f"https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra"
stem=f"{base}/junctions/02/{study}/sra.junctions.{study}.ALL."
def get(url):
    resp=requests.get(url,timeout=180);resp.raise_for_status()
    return io.BytesIO(resp.content)
with ThreadPoolExecutor(4) as pool:
    idf,rr,mm,md=list(pool.map(get,[stem+x+".gz" for x in ["ID","RR","MM"]]+[f"{base}/metadata/02/{study}/sra.sra.{study}.MD.gz"]))
ids=pd.read_table(idf,compression="gzip").merge(pd.read_table(md,compression="gzip"),on="rail_id",validate="one_to_one")
pieces=[]
for chunk in pd.read_table(rr,compression="gzip",usecols=["chromosome","start","end","strand"],chunksize=250000):
    pieces.append(chunk[(chunk.chromosome=="chr14") & (chunk.start.between(100734300,100734700)|chunk.end.between(100734300,100734700))])
edges=pd.concat(pieces);edges.index=edges.index+1
assert edges.index.is_unique and len(edges)>0
with gzip.GzipFile(fileobj=mm) as stream:
    line=stream.readline()
    assert line.startswith(b'%%MatrixMarket matrix coordinate integer')
    line=stream.readline()
    while line.startswith(b'%'):line=stream.readline()
    nrows,ncol,nnz=map(int,line.split());assert ncol==len(ids) and nrows>=max(edges.index)
    with tempfile.TemporaryFile() as out:
        regex=r"^("+"|".join(map(str,edges.index))+r")[[:space:]]"
        proc=subprocess.Popen(["rg","-e",regex,"--text","--no-filename","--no-line-number","-"],stdin=subprocess.PIPE,stdout=out)
        while block:=stream.read(2<<20):proc.stdin.write(block)
        proc.stdin.close();assert proc.wait()==0
        out.seek(0)
        counts=pd.read_csv(out,sep=r"\s+",header=None,names=["edge","col","reads"])
ids=ids.reset_index(drop=True);ids["col"]=ids.index+1
d=counts.merge(edges.rename_axis("edge").reset_index(),on="edge",validate="many_to_one").merge(ids[["col","rail_id","external_id","sample_acc","sample_title"]],on="col",validate="many_to_one")
d.to_csv(root/"fetal_dlk1_human_local_junctions.tsv.gz",sep="\t",index=False)
ids[["col","rail_id","external_id","sample_acc","sample_title"]].to_csv(root/"fetal_dlk1_human_libraries.tsv",sep="\t",index=False)
print(len(ids),len(edges),d.groupby(["start","end","strand"]).reads.sum().nlargest(20))
print(ids.sample_title.head())
