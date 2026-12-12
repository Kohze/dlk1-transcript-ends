"""Map published neural splice primers on the reference mouse exon chain and each local excision."""
from pathlib import Path
import sys,json
import pandas as pd
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
from p39_responder_branches import reference_sequence
ref=next(x for x in json.loads((root/"dlk1_mm10_refseq.json" if root.name=="source_data" else root.parent/"dlk1_adrenal_pacbio/dlk1_mm10_refseq.json").read_text())["ncbiRefSeq"] if x["name"]=="NM_010052.5")
exons=list(zip(map(int,ref["exonStarts"].strip(",").split(",")),map(int,ref["exonEnds"].strip(",").split(","))))
positions=[i for a,b in exons for i in range(a,b)]
seq="".join(reference_sequence("chr12",a,b) for a,b in exons)
f="CTGCACACCTGGGTTCTCTG"
r="TCCTCATCACCAGCCTCCTT"
rev=lambda x:x.translate(str.maketrans("ACGT","TGCA"))[::-1]
out=[]
for length in [0,219,225,279,285,303]:
 donor=109459832 if length in (279,285) else 109459892
 retained=[i for i,p in enumerate(positions) if not donor<=p<donor+length]
 sequence="".join(seq[i] for i in retained)
 a,b=sequence.find(f),sequence.find(rev(r))
 out.append(dict(excised=length,forward_hit=a,reverse_hit=b,amplicon=(b+len(r)-a if b>=a>=0 else None)))
print(pd.DataFrame(out))
pd.DataFrame(out).to_csv(root/"fetal_dlk1_ferron_amplicons.tsv",sep="\t",index=False)
