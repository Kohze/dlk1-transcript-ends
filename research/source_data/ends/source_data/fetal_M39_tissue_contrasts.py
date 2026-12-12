"""Age-specific liver minus forebrain contrasts on identical Dlk1 libraries."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
models = pd.read_table(root / "fetal_postnatal_M39_end_model_test.tsv")
joint = pd.read_table(root / "fetal_M39_joint_benchmark_end_model_test.tsv")
models = pd.concat([models, joint], ignore_index=True)
assert not models.duplicated(["model", "bam"]).any()
assert models.groupby("bam")["observed"].nunique().eq(1).all()
direct = joint.assign(model="Junction reads", predicted=joint.observed)
archive = joint.assign(model="Archived RSEM", predicted=joint.archive_RSEM)
rows = []
for (model, age), group in pd.concat([models, direct, archive]).groupby(["model", "age"]):
    liver = group[group.tissue.eq("liver")].predicted
    brain = group[group.tissue.eq("forebrain")].predicted
    assert len(liver) == len(brain) == 2
    rows.append(dict(model=model, age=age, liver=liver.mean(), forebrain=brain.mean(),
                     difference=liver.mean()-brain.mean(),
                     min_pair=liver.min()-brain.max(), max_pair=liver.max()-brain.min()))
pd.DataFrame(rows).to_csv(root / "fetal_M39_tissue_contrasts.tsv", sep="\t", index=False)

