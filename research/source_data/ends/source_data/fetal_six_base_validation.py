"""Compare transcripts carrying the selected splice junction with direct BAM fragments."""
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import pandas as pd

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from wgbs_fragments import RemoteBam

panel=pd.read_table(root/"fetal_six_base_candidates.tsv")
target=panel.iloc[0] if len(sys.argv)==1 else panel.set_index("gene",drop=False).loc[sys.argv[1]]
routes={tuple(sorted([target.donor,x])):label for x,label in [(target.low,"low"),(target.high,"high")]}
gtf=root.parent/"heart_reference/genes.gtf"
lines=subprocess.check_output(["rg","-F",target.gid,str(gtf)],encoding="utf8")
chains=defaultdict(list)
for line in lines.splitlines():
    chrom,_,kind,a,b,_,strand,_,attrs=line.split("\t")
    if kind=="exon":
        chains[re.search('transcript_id "([^"]+)"',attrs)[1]].append((int(a),int(b)))
mapping={}
for tx,chain in chains.items():
    seq=sorted(chain)
    calls={routes[edge] for left,right in zip(seq,seq[1:]) if (edge:=(left[1]+1,right[0]-1)) in routes}
    if calls:mapping[tx],=calls
assert set(target.tx_low.split(",")) <= {tx for tx in mapping if mapping[tx]=="low"}
assert set(target.tx_high.split(",")) <= {tx for tx in mapping if mapping[tx]=="high"}
libs=pd.read_table(root.parent/"dlk1_bam_sources.tsv")
def evaluate(lib):
    remote=RemoteBam(lib.url,lib.size)
    try:
        bam=remote.slice(target.chrom,min(min(k) for k in routes)-1200,max(max(k) for k in routes)+300)
    finally:remote.session.close()
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"locus.bam"
        path.write_bytes(bam)
        linux="/mnt/"+path.drive[0].lower()+path.as_posix()[2:]
        sam=subprocess.check_output(["wsl","-d","Ubuntu","--","samtools","view",linux],encoding="utf8")
    fragments=defaultdict(set)
    for line in sam.splitlines():
        q,flag,ch,pos,qual,cigar,*_=line.split("\t")
        flag=int(flag)
        if ch!=target.chrom or flag&0xf04 or int(qual)<30 or (flag&1 and not flag&2):continue
        start=int(pos)
        ops=[(int(n),op) for n,op in re.findall(r"(\d+)([MIDNSHP=X])",cigar)]
        for i,(n,op) in enumerate(ops):
            edge=(start,start+n-1)
            if op=="N" and edge in routes and 0<i<len(ops)-1:
                if all(t in "M=X" and m>=8 for m,t in (ops[i-1],ops[i+1])):
                    fragments[q].add(routes[edge])
            if op in "MDN=X":start+=n
    counts=Counter(next(iter(v)) for v in fragments.values() if len(v)==1)
    path,=root.parents[2].glob(f"{lib.tissue}/E{lib.age}/polyA_plus_RNA-seq/{lib.file_accession}.tsv")
    quant=pd.read_table(path,usecols=["transcript_id","TPM"],dtype={"transcript_id":str})
    tpm=quant.groupby(quant.transcript_id.map(mapping)).TPM.sum()
    return [lib.bam,lib.file_accession,lib.tissue,lib.age,counts["low"],counts["high"],tpm.low,tpm.high]
with ThreadPoolExecutor(4) as pool:
    data=pd.DataFrame(pool.map(evaluate,libs.itertuples()),columns="bam quant tissue age low_fragments high_fragments low_tpm high_tpm".split())
for out,a,b in [("fragment_share","high_fragments","low_fragments"),("tpm_share","high_tpm","low_tpm")]:
    data[out]=100*data[a]/(data[a]+data[b])
filename="fetal_six_base_validation.tsv" if len(sys.argv)==1 else f"fetal_six_base_validation_{target.gene}.tsv"
data.to_csv(root/filename,sep="\t",index=False)
print(data.round(2).to_string(index=False))
