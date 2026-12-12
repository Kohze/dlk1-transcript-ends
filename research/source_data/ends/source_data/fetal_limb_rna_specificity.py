"""Audit exact Dlk1 junction words against the mm10 primary assembly and GENCODE M21 transcripts."""
from collections import Counter
import gzip
from pathlib import Path
import ahocorasick
import pandas as pd
root=Path(__file__).resolve().parent
reference=root.parent/"heart_reference"
words=pd.read_table(root/"fetal_limb_rna_words.tsv")
autom=ahocorasick.Automaton()
for word in words.sequence:autom.add_word(word,word)
autom.make_automaton()
hits=Counter()
for label,file,opener in [("genome","genome.fa",open),("transcript","gencode.vM21.transcripts.fa.gz",gzip.open)]:
    with opener(reference/file,"rt",encoding="ascii") as f:
        name=""
        tail=""
        pieces=[]
        size=0
        def flush():
            global tail,pieces,size
            sequence=tail+"".join(pieces).upper()
            for end,word in autom.iter(sequence):
                if end>=len(tail):hits[label,name,word]+=1
            tail=sequence[-29:]
            pieces=[]
            size=0
        for line in f:
            if line.startswith(">"):
                flush()
                name=line[1:].split()[0]
                tail=""
            else:
                pieces.append(line.strip())
                size+=len(line)-1
                if size>=2**20:flush()
        flush()
out=pd.DataFrame([(*k,n) for k,n in hits.items()],columns=["reference","record","sequence","count"])
out.to_csv(root/"fetal_limb_rna_word_hits.tsv",sep="\t",index=False)
print(out.groupby("reference")["count"].sum())
print(out.query("reference=='transcript'").record.str.split("|",regex=False).str[5].unique())
