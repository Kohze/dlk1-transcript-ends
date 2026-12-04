"""Test whether apparent donor-acceptor routes can be read as continuous mouse genomic sequence."""
from pathlib import Path
from collections import defaultdict,Counter
import gzip
import sys
import ahocorasick
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
g=pd.read_table(root/"fetal_embryo_donor_geometry_validation.tsv.gz",dtype={"near":str,"far":str}).drop_duplicates(["chrom","strand","donor1","donor2","near","far"])
edges=set()
for r in g.itertuples():
    for donor in (r.donor1,r.donor2):
        for acc in map(int,(r.near+","+r.far).split(",")):
            edges.add((r.chrom,r.strand,donor,acc,str(r.genes)))
labels=defaultdict(set)
for ch,strand,donor,acc,gene in sorted(edges):
    low,high=sorted([donor,acc])
    for width in [12,20,30]:
        seq=reference_sequence(ch,low-1-width,low-1)+reference_sequence(ch,high,high+width)
        for word in [seq,seq.translate(str.maketrans("ACGT","TGCA"))[::-1]]:
            labels[word].add((ch,strand,donor,acc,gene,width))
auto=ahocorasick.Automaton()
for word in labels:auto.add_word(word,word)
auto.make_automaton()
hits=defaultdict(Counter)
genes=defaultdict(set)
example={}
ref=root.parent/"heart_reference"
for kind,path,opener in [("genome",ref/"genome.fa",open),("rna",ref/"gencode.vM21.transcripts.fa.gz",gzip.open)]:
    with opener(path,"rt",encoding="ascii") as f:
        name="";offset=0;tail="";parts=[];size=0
        def flush():
            global offset,tail,parts,size
            seq=tail+"".join(parts).upper()
            for end,word in auto.iter(seq):
                if end<len(tail):continue
                for key in labels[word]:
                    hits[key][kind]+=1
                    if kind=="rna":genes[key].add(name.split("|")[5])
                    elif key not in example:example[key]=f"{name}:{offset-len(tail)+end-len(word)+1}"
            tail=seq[-59:];offset+=size;parts=[];size=0
        for line in f:
            if line.startswith(">"):
                flush();name=line[1:].split()[0];offset=0;tail=""
            else:
                piece=line.strip();parts.append(piece);size+=len(piece)
                if size>=2**20:flush()
        flush()
data=[]
for ch,strand,donor,acc,gene in sorted(edges):
    for w in [12,20,30]:
        key=(ch,strand,donor,acc,gene,w)
        data.append(dict(chrom=ch,strand=strand,donor=donor,acceptor=acc,genes=gene,anchor=w,
                    genomic=hits[key]["genome"],transcripts=hits[key]["rna"],rna_genes=",".join(sorted(genes[key])),example_contiguous=example.get(key,"")))
d=pd.DataFrame(data)
d.to_csv(root/"fetal_embryo_donor_geometry_specificity.tsv",sep="\t",index=False)
print(d.query("genes=='Ubb' and anchor==30").to_string(index=False))
