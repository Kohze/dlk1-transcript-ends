"""Find both Tjp2 junctions on single primary ENCODE long-read alignments."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import pandas as pd
import requests

root=Path(__file__).resolve().parent

edge={(24193830,24224850):"U1",(24138833,24224850):"U2",(24095585,24096583):"T1",(24095591,24096583):"T2"}
probes=pd.read_table(root/"fetal_tjp2_refseq_probes.tsv").drop_duplicates("junction").set_index("junction").probe
reference=probes.map(lambda s:s.translate(str.maketrans("ACGT","TGCA"))[::-1])
def extract(s):
    cache=root.parents[2]/"analysis_cache"/"tjp2_long_reads"
    cache.mkdir(parents=True,exist_ok=True)
    path=cache/(s.bam+".bam")
    if not path.exists():
        partial=path.with_suffix(".part")
        with requests.get(s.bam_url,stream=True,timeout=240) as response,partial.open("wb") as dest:
            response.raise_for_status()
            for chunk in response.iter_content(2**20):dest.write(chunk)
        assert partial.stat().st_size==s.bam_size
        partial.replace(path)
    linux="/mnt/"+path.drive[0].lower()+path.as_posix()[2:]
    sam=subprocess.check_output(["wsl","-d","Ubuntu","--","samtools","view","-e",'rname=="chr19" && pos>=24092000 && pos<=24227000',linux],encoding="utf8")
    rows=[]
    for line in sam.splitlines():
        read,flag,ch,start,qual,cigar,_,_,_,seq,*_=line.split("\t")
        if int(flag)&0xf04 or int(qual)<30 or ch!="chr19":continue
        pos,q=int(start),0
        calls=[]
        verified=[]
        for n,op in re.findall(r"(\d+)([MIDNSHP=X])",cigar):
            n=int(n)
            if op=="N" and (pos,pos+n-1) in edge:
                label=edge[(pos,pos+n-1)]
                calls.append(label)
                if seq[q-16:q+16]==reference[label]:verified.append(label)
            if op in "MDN=X":pos+=n
            if op in "MIS=X":q+=n
        if calls:rows.append([s.bam,s.biosample,read,start,cigar,",".join(sorted(calls)),",".join(sorted(verified))])
    return rows
manifest=root/"fetal_tjp2_longread_candidates.tsv"
if not manifest.exists():
    project=root.parents[2]
    samples=pd.read_table(project/"metadata/files.tsv",low_memory=False)
    src=pd.read_table(root.parent/"fn1_long_read_sources.tsv").merge(samples[
        ["file_accession","relative_path","biosample","experiment","stage","tissue"]],on="file_accession",validate="one_to_one")
    counts=[]
    for r in src.itertuples():
        q=pd.read_table(project/r.relative_path)
        col,=[v for v in q.columns if v.startswith("rep") and r.experiment in v]
        counts.append(q.loc[q.annot_gene_id.str.split(".").str[0]=="ENSMUSG00000024812",col].sum())
    src.assign(reads=counts).to_csv(manifest,sep="\t",index=False)
src=pd.read_table(manifest)
group=src.groupby(["tissue","stage"]).reads.sum().idxmax()
use=src[(src.tissue==group[0])&(src.stage==group[1])]
with ThreadPoolExecutor(4) as pool:
    rows=[r for rr in pool.map(extract,use.itertuples()) for r in rr]
t=pd.DataFrame(rows,columns="bam biosample read start cigar junctions exact".split())
assert not t.duplicated(["bam","read"]).any()
t.to_csv(root/"fetal_tjp2_longread_calls.tsv.gz",sep="\t",index=False)
print(group,t.groupby(["bam","junctions"]).size().unstack(fill_value=0).to_string())
print(t.groupby("exact").size())
