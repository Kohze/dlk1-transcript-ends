"""Audit the local junction and the entire aligned intron chain in liver long reads."""
from pathlib import Path
import re
import pandas as pd

root = Path(__file__).resolve().parent
motifs = pd.read_table(root/"fetal_dlk1_orthologous_splice_motifs.tsv", dtype={"site":str})
rows = []
for genome, filename in [("hg38","fetal_dlk1_human_liver_cls_reads.tsv.gz"),("mm10","fetal_liver_cls_reads.tsv.gz")]:
    sites = motifs[motifs.genome == genome].set_index("site")
    donor = sites.at["C","boundary0"]
    for r in pd.read_table(root/filename).itertuples():
        pos = r.start
        gaps = []
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", r.cigar):
            if op == "N":
                gaps.append((pos,pos+int(n)))
            if op in "MDN=X":
                pos += int(n)
        for label in ["111","117","195"]:
            end = sites.at[label,"boundary0"]
            if (donor,end) in gaps:
                word = sites.at["C","left"] + sites.at[label,"right"]
                rows.append(dict(genome=genome,read=r.read,capture=r.capture,platform=r.platform,
                                 start0=r.start,end0=r.end,excised_bases=end-donor,exact15=word in r.sequence,
                                 introns=",".join(f"{a}-{b}" for a,b in gaps),mapq=r.mapq,tail=r.softclip,source=r.source))
pd.DataFrame(rows).to_csv(root/"fetal_dlk1_liver_longread_support.tsv",sep="\t",index=False)
