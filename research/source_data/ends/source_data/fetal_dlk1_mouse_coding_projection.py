"""Translate candidate local splice junctions on a single declared reference backbone."""
from pathlib import Path
import requests
import pandas as pd
from itertools import product
table=dict(zip(map("".join,product("TCAG",repeat=3)),"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
def translate(s):
    assert len(s)%3==0
    return "".join(table[s[i:i+3]] for i in range(0,len(s),3))
root=Path(__file__).resolve().parent
def get(path,params=None):
    r=requests.get(path,params=params,timeout=45);r.raise_for_status();return r.json()
j=get("https://api.genome.ucsc.edu/getData/track",dict(genome="mm10",track="ncbiRefSeq",chrom="chr12",start=109459830,end=109460200))
ref=next(q for q in j["ncbiRefSeq"] if q["name"]=="NM_010052.5")
lo,hi=ref["cdsStart"],ref["cdsEnd"]
dna=get("https://api.genome.ucsc.edu/getData/sequence",dict(genome="mm10",chrom="chr12",start=lo,end=hi))["dna"].upper()
exons=[(max(lo,int(a)),min(hi,int(b))) for a,b in zip(ref["exonStarts"].strip(",").split(","),ref["exonEnds"].strip(",").split(",")) if int(a)<hi and int(b)>lo]
assert ref["strand"]=="+"
cds="".join(dna[a-lo:b-lo] for a,b in exons)
seq=translate(cds);assert seq.endswith("*") and seq.count("*")==1
uniprot=get("https://rest.uniprot.org/uniprotkb/Q09163.json")
uniseq=uniprot["sequence"]["value"]
assert len(uniseq)==len(seq)-1
features=[(r["type"],r.get("description",""),r["location"]["start"]["value"],r["location"]["end"]["value"]) for r in uniprot["features"] if r["type"] in ["Transmembrane","Domain","Topological domain","Chain","Signal"]]
print(features);print("ref differences",[(i+1,a,b) for i,(a,b) in enumerate(zip(seq[:-1],uniseq)) if a!=b])
q=109459892
idx=sum(max(0,min(q,b)-a) for a,b in exons)
out=[]
for acc in [109460111,109460117,109460195]:
    length=acc-q
    assert length%3==0 and exons[-1][0]<q<acc<exons[-1][1]
    prot=translate(cds[:idx]+cds[idx+length:])
    assert prot.count("*")==1 and prot[-1]=="*"
    first=idx//3+1;last=(idx+length-1)//3+1
    out.append(dict(reference=ref["name"],donor0=q,acceptor0=acc,excised_bases=length,protein_length=len(prot)-1,
                    codon_phase=idx%3,first_affected_reference_codon=first,last_affected_reference_codon=last,
                    junction_residue=prot[first-1],canonical_segment=seq[first-1:last],product_junction=prot[first-7:first+6],
                    domains="|".join(f"{typ} {name} {a}-{b}" for typ,name,a,b in features if typ in ["Domain","Transmembrane"] and b>=first and a<=last)))
print(pd.DataFrame(out).to_string(index=False))
pd.DataFrame(out).to_csv(root/"fetal_dlk1_mouse_coding_projection.tsv",sep="\t",index=False)
