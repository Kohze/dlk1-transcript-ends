"""Locate every paired haplotype anchor, allowing variable spacing, in mm10 and M21 transcripts."""
from pathlib import Path
import gzip
import pandas as pd
from fetal_limb_dnmt3b_target_haplotypes import rules
root=Path(__file__).resolve().parent
ref=root.parent/"heart_reference"
out=[]
for kind,path,opener in [("genome",ref/"genome.fa",open),("transcript",ref/"gencode.vM21.transcripts.fa.gz",gzip.open)]:
    with opener(path,"rb") as stream:
        name=""
        tail=b""
        offset=0
        parts=[]
        size=0
        def flush():
            global offset,tail,parts,size
            seq=tail+b"".join(parts).upper()
            for target,forward,reference,pattern in rules:
                for m in pattern.finditer(seq):
                    if m.end()>len(tail):
                        out.append(dict(reference=kind,record=name,target=target,forward=forward,
                                        start0=offset-len(tail)+m.start(),end0=offset-len(tail)+m.end()))
            tail=seq[-87:]
            offset+=size
            parts=[]
            size=0
        for line in stream:
            if line.startswith(b">"):
                flush()
                name=line[1:].split()[0].decode()
                tail=b""
                offset=0
            else:
                piece=line.strip()
                parts.append(piece)
                size+=len(piece)
                if size>=2**20:flush()
        flush()
df=pd.DataFrame(out)
df.to_csv(root/"fetal_limb_dnmt3b_haplotype_specificity.tsv",sep="\t",index=False)
g=df.query("reference=='genome'")
assert len(g)==2 and set(g.record)=={"chr2"} and g.forward.all() and g.target.nunique()==2
t=df.query("reference=='transcript'")
assert len(t)>0 and set(t.record.str.split("|",regex=False).str[5])=={"Dnmt3b"}
print(df.groupby(["reference","target"]).size())
