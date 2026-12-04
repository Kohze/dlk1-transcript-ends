"""Find complete 150-base idealized split reads that match contiguous reference sequence."""
from pathlib import Path
from collections import defaultdict
import gzip
import sys
import ahocorasick
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
targets=[("Ubb","chr11",62552597,62552824),("Ubb","chr11",62552650,62552877)]
targets += [("Dlk1","chr12",d,a) for d in [109459833,109459893] for a in [109460042,109460045,109460111,109460117]]
words=defaultdict(set)
for gene,ch,d,a in targets:
    before=reference_sequence(ch,d-151,d-1);after=reference_sequence(ch,a,a+150)
    for k in range(12,139):
        w=before[-k:]+after[:150-k]
        for seq in [w,w.translate(str.maketrans("ACGT","TGCA"))[::-1]]:
            words[seq].add((gene,d,a,k))
auto=ahocorasick.Automaton()
for seq in words:auto.add_word(seq,seq)
auto.make_automaton()
hits=defaultdict(set)
ref=root.parent/"heart_reference"
for mode,path,opener in [("genome",ref/"genome.fa",open),("rna",ref/"gencode.vM21.transcripts.fa.gz",gzip.open)]:
    with opener(path,"rt",encoding="ascii") as f:
        name="";offset=0;tail="";parts=[];size=0
        def flush():
            global offset,tail,parts,size
            seq=tail+"".join(parts).upper()
            for end,word in auto.iter(seq):
                if end<len(tail):continue
                for key in words[word]:
                    label=f"{name}:{offset-len(tail)+end-149}" if mode=="genome" else name.split("|")[5]
                    hits[key,mode].add(label)
            tail=seq[-149:];offset+=size;parts=[];size=0
        for line in f:
            if line.startswith(">"):
                flush();name=line[1:].split()[0];offset=0;tail=""
            else:
                piece=line.strip();parts.append(piece);size+=len(piece)
                if size>=2**20:flush()
        flush()
data=[]
for gene,ch,d,a in targets:
    for k in range(12,139):
        key=(gene,d,a,k)
        genomic=hits[key,"genome"];transcripts=hits[key,"rna"]
        data.append(dict(gene=gene,donor1=d,acceptor1=a,anchor=k,genomic=len(genomic),locations=",".join(sorted(genomic)),
                         other_genes=",".join(sorted(transcripts-{gene})),transcript_genes=",".join(sorted(transcripts))))
data=pd.DataFrame(data)
data.to_csv(root/"fetal_embryo_full_read_geometry_specificity.tsv.gz",sep="\t",index=False)
print(data.assign(matches=data.genomic>0,other=data.other_genes!="").groupby(["gene","donor1","acceptor1"])[["matches","other"]].sum())
