"""Audit both assembly records labelled Dlk1 in the deposited GSE132034 gene tables."""
import gzip
import io
from pathlib import Path
import tarfile
import pandas as pd
import requests

root=Path(__file__).resolve().parent
atlas="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132034/suppl/GSE132034_RAW.tar"
assembly="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.22_GRCm38.p2/GCF_000001635.22_GRCm38.p2_assembly_report.txt"
r=requests.get(assembly,timeout=35);r.raise_for_status()
row,=[l for l in r.text.splitlines() if "\tNW_004450261.1\t" in l]
assert row.split("\t")[:3]==["MG4180_PATCH","fix-patch","12"]
ref=requests.get("https://api.genome.ucsc.edu/getData/sequence",
                 params={"genome":"mm10","chrom":"chr12","start":109459790,"end":109460160},timeout=30)
ref.raise_for_status()
fragment=ref.json()["dna"].upper()
patch=requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                   params={"db":"nuccore","id":"NW_004450261.1","rettype":"fasta","retmode":"text",
                           "seq_start":78901,"seq_stop":89500},timeout=30)
patch.raise_for_status()
sequence="".join(patch.text.splitlines()[1:]).upper()
assert len(fragment)==370 and sequence.count(fragment)==1 and sequence.find(fragment)+78901==85889
def fetch_locus(accession,start,end):
    response=requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                          params={"db":"nuccore","id":accession,"rettype":"fasta","retmode":"text",
                                  "seq_start":start,"seq_stop":end},timeout=30)
    response.raise_for_status()
    dna="".join(response.text.splitlines()[1:]).upper()
    assert len(dna)==end-start+1
    return dna
chromosome=fetch_locus("NC_000078.6",109452822,109463336)
replacement=fetch_locus("NW_004450261.1",78920,89434)
assert len(chromosome)==10515 and chromosome==replacement
r=requests.get(atlas,timeout=60);r.raise_for_status()
rows=[]
with tarfile.open(fileobj=io.BytesIO(r.content)) as archive:
    for member in archive:
        if not member.name.endswith(".txt.gz"):
            continue
        with gzip.open(archive.extractfile(member)) as file:
            data=pd.read_table(file)
        hits=data[data.gene_short_name=="Dlk1"].set_index("gene_id")
        assert set(hits.index)=={"gene29463","gene46862"}
        primary=hits.loc["gene29463"];patch=hits.loc["gene46862"]
        rows.append(dict(file=member.name,primary_locus=primary.locus,patch_locus=patch.locus,
                         primary_FPKM=primary.FPKM,patch_FPKM=patch.FPKM))
d=pd.DataFrame(rows).sort_values("file")
assert len(d)==15 and d.primary_FPKM.min()>0
d["patch_to_primary"]=d.patch_FPKM/d.primary_FPKM
d.to_csv(root/"fetal_atlas_patch.tsv",sep="\t",index=False)
print(d[["file","primary_FPKM","patch_FPKM","patch_to_primary"]].to_string(index=False))
