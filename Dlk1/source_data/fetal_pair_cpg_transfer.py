"""Test transfer of a five-CpG protection profile across held-out Dlk1 tissues."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
pairs = pd.read_table(root/"fetal_pair_cpg_matched.tsv").query("min_wgbs>=5 and min_donor>=5")
keys = ["tissue","day"]
features = pairs.pivot(index=keys,columns="site",values="delta_protection")
targets = pairs.groupby(keys).delta_gap
assert targets.nunique().eq(1).all() and features.notna().all().all()
y = targets.first().reindex(features.index).to_numpy()
tissue = features.index.get_level_values("tissue").to_numpy()
x = features.to_numpy()
assert len(y)==13
# The final assignment (all signs positive) is the recorded specimen ordering.
signs = np.array(list(product([-1,1],repeat=len(y))))
labels = signs*y
rows = []
for model in ["upstream site","regional mean","five sites"]:
    predictions = np.zeros_like(labels)
    for name in np.unique(tissue):
        train = tissue!=name
        w = np.array([1/(tissue[train]==t).sum() for t in tissue[train]])
        w /= w.sum()
        design = x if model=="five sites" else (
            features[[109459771]].to_numpy() if model=="upstream site" else x.mean(axis=1,keepdims=True))
        # Through-origin predictions reverse sign when the specimen order reverses.
        # Scale on the training tissues only. Fixed unit ridge on weighted mean loss.
        standardized = design/np.sqrt(w @ (design[train]**2))
        train_x = standardized[train]
        smoother = standardized[~train] @ np.linalg.solve(
            train_x.T @ (w[:,None]*train_x)+np.eye(train_x.shape[1]),train_x.T*w)
        predictions[:,~train] = labels[:,train] @ smoother.T
    weights = np.array([1/(tissue==t).sum() for t in tissue])/len(np.unique(tissue))
    error = np.abs(labels-predictions) @ weights
    baseline = np.abs(y) @ weights
    tail = (error <= error[-1]+1e-10).mean()
    for i,(name,day) in enumerate(features.index):
        rows.append(dict(model=model,tissue=name,day=day,observed=y[i],predicted=predictions[-1,i]))
    print(model,"MAE",error[-1],"baseline",baseline,"difference",error[-1]-baseline,"exact one-sided P",tail)
pd.DataFrame(rows).to_csv(root/"fetal_pair_cpg_transfer_predictions.tsv",sep="\t",index=False)
