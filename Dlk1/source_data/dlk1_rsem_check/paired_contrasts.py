"""Reproduce the paired M39 annotation intervention from deposited RSEM output summaries."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
data = pd.read_table(root / "benchmark.tsv")
key = ["bam", "tissue", "age"]
wide = data.pivot(index=key, columns="model", values="abs_difference")
change = wide["M39"] - wide["M39_plus6"]
assert len(change) == 8 and change.notna().all()
result = change.rename("error_reduction_pp").reset_index()
result.to_csv(root / "paired_error_reduction.tsv", sep="\t", index=False)
print(result.to_string(index=False))
for pair, group in result.groupby(["tissue","age"]):
    remaining = result.drop(group.index)
    print(pair, "pair mean", group.error_reduction_pp.mean(),
          "mean leaving out pair", remaining.error_reduction_pp.mean())
