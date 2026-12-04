"""Resume byte-validated WGBS prefixes using parallel range retrieval and a separate staging directory."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import shutil
import time
import pandas as pd
import requests
from fetal_limb_dnmt3b_target_dna import sources,scan,patterns,cache
from fetal_limb_dnmt3b_dna_allele_counts import report
root=Path(__file__).resolve().parent
stage=cache/"parallel"
stage.mkdir(exist_ok=True)
boundary=512<<20
chunk=128<<20
goal=4096<<20
samples=sources()
def fetch(task):
    r,offset=task
    end=min(offset+chunk,goal)-1
    dest=stage/f"{r.run_accession}_{offset}.segment"
    if dest.exists() and dest.stat().st_size==end+1-offset:return dest
    tmp=dest.with_suffix(".part")
    for attempt in range(5):
        try:
            with requests.get(r.fastq,headers={"Range":f"bytes={offset}-{end}"},stream=True,timeout=(15,100)) as response:
                response.raise_for_status()
                assert response.status_code==206 and response.headers["Content-Range"]==f"bytes {offset}-{end}/{r.size}"
                with tmp.open("wb") as file:
                    for part in response.iter_content(2<<20):file.write(part)
            assert tmp.stat().st_size==end+1-offset
            tmp.replace(dest)
            return dest
        except (requests.RequestException,AssertionError):
            if attempt==4:raise
            time.sleep(2**attempt)
rows=list(samples.itertuples())
tasks=[(r,p) for p in range(boundary,goal,chunk) for r in rows]
def validated_prefix(r):
    prefix=stage/(r.run_accession+"_1.prefix")
    qc=stage/f"{r.run_accession}_{goal}_dna.qc.tsv"
    if not (prefix.is_file() and prefix.stat().st_size==goal and qc.is_file()):return False
    row=pd.read_table(qc).iloc[0]
    return row.run==r.run_accession and row.compressed_bytes==goal and row.complete_reads>0
needed=[task for task in tasks if not validated_prefix(task[0])]
with ThreadPoolExecutor(16) as pool:list(pool.map(fetch,needed))
# Joining in private staging lets the existing sequential download continue without competing writes.
rules=patterns()
pfile=stage/"paired_flanks.regex"
pfile.write_bytes(b"\n".join(rule[-1] for rule in rules)+b"\n")
import fetal_limb_dnmt3b_target_dna as impl
impl.cache=stage
def finish(r):
    if validated_prefix(r):return scan(r,goal,pfile,rules,True)
    src=cache/(r.run_accession+"_1.prefix")
    assert src.stat().st_size>=boundary
    dest=stage/src.name
    assembling=stage/(src.name+".assembling")
    with assembling.open("wb") as output,src.open("rb") as f:
        for i in range(boundary//(1<<20)):
            block=f.read(1<<20)
            assert len(block)==1<<20
            output.write(block)
        for pos in range(boundary,goal,chunk):
            with (stage/f"{r.run_accession}_{pos}.segment").open("rb") as segment:shutil.copyfileobj(segment,output,1<<20)
    assert assembling.stat().st_size==goal
    assembling.replace(dest)
    return scan(r,goal,pfile,rules,True)
with ThreadPoolExecutor(4) as pool:hits=pd.concat(list(pool.map(finish,rows)),ignore_index=True)
out=root/"fetal_limb_dnmt3b_target_dna_hits.tsv"
tmp=stage/"verified_hits.tsv"
hits.to_csv(tmp,sep="\t",index=False)
tmp.replace(out)
counts=report(hits,pd.read_table(root/"fetal_limb_dnmt3b_haplotype_counts.tsv",keep_default_na=False),samples)
counts.to_csv(root/"fetal_limb_dnmt3b_dna_allele_counts.tsv",sep="\t",index=False)
qc=pd.concat(pd.read_table(stage/f"{r.run_accession}_{goal}_dna.qc.tsv") for r in rows)
qc.to_csv(root/"fetal_limb_dnmt3b_dna_sampling.tsv",sep="\t",index=False)
print(qc.to_string(index=False),counts.to_string(index=False),flush=True)
