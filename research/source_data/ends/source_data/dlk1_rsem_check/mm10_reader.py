"""Read zero-based half-open mm10 sequence from the release window, indexed FASTA or UCSC."""
from functools import lru_cache
import os
from pathlib import Path
import requests
BASE=Path(__file__).resolve().parent
LEFT,RIGHT=109440000,109470000

@lru_cache(maxsize=1)
def window():
    return (BASE/"mm10_chr12_109440000_109470000.fa").read_text().splitlines()[1]

@lru_cache(maxsize=4)
def fasta_index(path):
    with open(str(path)+".fai") as f:
        return {r[0]:tuple(map(int,r[1:5])) for r in (line.split() for line in f)}

@lru_cache(maxsize=8192)
def reference_sequence(chrom,a,b):
    if not 0<=a<=b:raise ValueError((chrom,a,b))
    if chrom=="chr12" and LEFT<=a<=b<=RIGHT:
        seq=window()[a-LEFT:b-LEFT]
    elif os.environ.get("DLK1_MM10_FASTA"):
        path=Path(os.environ["DLK1_MM10_FASTA"])
        length,offset,width,stride=fasta_index(path)[chrom]
        if b>length:raise ValueError((chrom,a,b))
        def physical(p):return offset+p//width*stride+p%width
        with path.open("rb") as f:
            f.seek(physical(a));seq=b"".join(f.read(physical(b)-physical(a)).split()).decode().upper()
    else:
        response=requests.get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome="mm10",chrom=chrom,start=a,end=b),timeout=45)
        response.raise_for_status();seq=response.json()["dna"].upper()
    if len(seq)!=b-a:raise ValueError((chrom,a,b,len(seq)))
    return seq
