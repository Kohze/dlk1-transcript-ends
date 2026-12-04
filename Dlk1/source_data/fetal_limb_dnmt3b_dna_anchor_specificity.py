"""Locate every paired haplotype anchor, allowing variable spacing, in mm10 and M21 transcripts."""
from pathlib import Path
import gzip
import pandas as pd
import re
from fetal_limb_dnmt3b_target_haplotypes import gaps,reference_sequence,rev
rules=[]
for target,(a,b) in gaps.items():
    left=reference_sequence("chr2",a-19,a).encode()
    right=reference_sequence("chr2",b,b+19).encode()
    for forward,x,y in [(True,left,right),(False,rev(right),rev(left))]:
        for old,new in [(b"C",b"T"),(b"G",b"A")]:
            rules.append((target,forward,old,new,re.compile(x.replace(old,new)+b"[ACGT]{0,60}"+y.replace(old,new))))
root=Path(__file__).resolve().parent
ref=root.parent/"heart_reference"
out=[]
for kind,path,opener in [("genome",ref/"genome.fa",open)]:
    with opener(path,"rb") as stream:
        name=""
        tail=b""
        offset=0
        parts=[]
        size=0
        def flush():
            global offset,tail,parts,size
            seq=tail+b"".join(parts).upper()
            converted={b"C":seq.replace(b"C",b"T"),b"G":seq.replace(b"G",b"A")}
            for target,forward,old,new,pattern in rules:
                for m in pattern.finditer(converted[old]):
                    if m.end()>len(tail):
                        out.append(dict(reference=kind,record=name,target=target,forward=forward,chemistry=old.decode()+new.decode(),
                                        start0=offset-len(tail)+m.start(),end0=offset-len(tail)+m.end()))
            tail=seq[-97:]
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
df.to_csv(root/"fetal_limb_dnmt3b_dna_anchor_specificity.tsv",sep="\t",index=False)
g=df.query("reference=='genome'")
assert len(g)==4 and g.forward.all() and set(g.record)=={"chr2"}
assert g.groupby("target").chemistry.nunique().eq(2).all()
print(g.to_string(index=False))
