"""Check CLS splice assignments with exact junction words, tail and end on the same record."""
from pathlib import Path
import pandas as pd
import requests

root = Path(__file__).resolve().parent
begin, stop = 109459840, 109460750
ref_file = root / "fetal_liver_cls_mm10_sequence.txt"
if not ref_file.exists():
    response = requests.get("https://api.genome.ucsc.edu/getData/sequence",
                            params=dict(genome="mm10", chrom="chr12", start=begin, end=stop), timeout=40)
    response.raise_for_status()
    ref_file.write_text(response.json()["dna"].upper())
seq = ref_file.read_text().strip()
assert len(seq) == stop-begin
def region(a,b):
    return seq[a-begin:b-begin]

words = {route:region(109459880,109459892)+region(pos,pos+12)
         for route,pos in [("C",109460111),("C2",109460117)]}
data = pd.read_table(root/"fetal_liver_cls_reads.tsv.gz").fillna("")
strict = data[data.apply(lambda r: [k for k,w in words.items() if w in r.sequence] == [r.route],axis=1)].copy()
strict["adjacent_A8"] = strict.softclip.str.startswith("AAAAAAAA")
strict["proximal"] = strict.end.between(109460592,109460652)
strict["exact_mode"] = strict.end.eq(109460622)
strict["first_exon_span"] = strict.start.lt(109458203)
assert not strict.duplicated(["platform","capture","read"]).any()
strict.drop(columns="sequence").to_csv(root/"fetal_liver_cls_confirmed.tsv",sep="\t",index=False)
summary = strict.groupby(["capture","platform","route"]).agg(
    exact_reads=("read","size"), proximal=("proximal","sum"), adjacent_A8=("adjacent_A8","sum"),
    proximal_A8=("read",lambda v:(strict.loc[v.index,"proximal"] & strict.loc[v.index,"adjacent_A8"]).sum()),
    at_mode_A8=("read",lambda v:(strict.loc[v.index,"exact_mode"] & strict.loc[v.index,"adjacent_A8"]).sum()))
summary.to_csv(root/"fetal_liver_cls_counts.tsv",sep="\t")
print(summary.to_string())
print("Reference after modal end:",region(109460622,109460642))
