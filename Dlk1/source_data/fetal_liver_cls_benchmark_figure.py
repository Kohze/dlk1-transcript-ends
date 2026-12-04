"""Score identical held-out fragments across annotation sets and the training-junction baseline."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
stem="fetal_liver_cls_benchmark"
fits=pd.read_table(root/(stem+"_end_model_test.tsv"))
folds=pd.read_table(root/(stem+"_end_model_folds.tsv"))
baselines=pd.read_table(root/"fetal_M39_junction_benchmark_folds.tsv").query('model=="Training junctions"')
keys=["bam","fold","test_C","test_C2"]
assert len(folds.merge(baselines[keys],validate="many_to_one"))==len(folds)
folds=pd.concat([folds,baselines[folds.columns]],ignore_index=True)
folds["n"]=folds.test_C+folds.test_C2
folds["brier_sum"]=folds.test_C2*(1-folds.predicted)**2+folds.test_C*folds.predicted**2
scores=folds.groupby(["bam","model"]).agg(n=("n","sum"),brier_sum=("brier_sum","sum")).reset_index()
scores["brier"]=scores.brier_sum/scores.n
scores=scores.merge(fits.query('model=="M39"')[["bam","tissue","age","observed"]],validate="many_to_one")
scores.to_csv(root/(stem+"_brier.tsv"),sep="\t",index=False)
print(scores.groupby("model").brier.mean())
pivot=fits.pivot(index="bam",columns="model",values="compatible")
print("Additional compatible reads with target structures:",(pivot["CLS C and C2"]-pivot["M39"]).tolist())
models=["M39","CLS competing forms","CLS C and C2","CLS all"]
colors=["#737373","#a56a26","#80598e","#16726c"]
# Transfer a prediction from the other specimen at the same age and tissue.
native = fits.loc[fits.model.eq("M39"), ["bam", "biosample", "tissue", "age", "observed", "informative"]]
assert native.biosample.is_unique and native.groupby(["tissue","age"]).size().eq(2).all()
peers = native.merge(native, on=["tissue","age"], suffixes=("_source","_target"))
peers = peers.loc[peers.biosample_source.ne(peers.biosample_target)].copy()
pred = fits.pivot(index="bam",columns="model",values="predicted")
for label, prob in {"native": peers.bam_source.map(pred["M39"]),
                    "six": peers.bam_source.map(pred["CLS C and C2"]),
                    "junction": peers.observed_source}.items():
    peers[label+"_prediction"] = prob
    peers[label+"_error"] = (prob-peers.observed_target).abs()
assert len(peers)==8 and peers.notna().all().all()
peers.to_csv(root/(stem+"_specimen_transfer.tsv"),sep="\t",index=False)
# Match target counting precision at fixed predictions. Each liver target uses
# both forebrain target depths at its own age, with equal weight.
from scipy.stats import hypergeom
depth_rows = []
for r in peers.loc[peers.tissue.eq("liver")].itertuples():
    depths = native.loc[native.tissue.eq("forebrain") & native.age.eq(r.age)]
    n = r.informative_target
    hits = round(n*r.observed_target/100)
    assert np.isclose(100*hits/n,r.observed_target)
    for depth in depths.itertuples():
        m = depth.informative
        counts = np.arange(max(0,m-n+hits),min(m,hits)+1)
        prob = hypergeom.pmf(counts,n,hits,m)
        assert np.isclose(prob.sum(),1)
        for label in ("native","six","junction"):
            prediction = getattr(r,label+"_prediction")
            error = np.dot(prob,abs(100*counts/m-prediction))
            depth_rows.append((r.bam_target,depth.bam,n,m,label,error))
depth_table=pd.DataFrame(depth_rows,columns=["liver_target","forebrain_depth_source","original_depth","matched_depth","model","expected_absolute_error"])
depth_table.to_csv(root/(stem+"_target_depth_transfer.tsv"),sep="\t",index=False)
print(depth_table.groupby("model").expected_absolute_error.mean())
fig,(a,b,c)=plt.subplots(1,3,figsize=(11,4.2),gridspec_kw={"width_ratios":[1.45,1,.95]},layout="constrained")
libs=fits.query('model=="M39"').sort_values(["tissue","age","bam"]).reset_index(drop=True)
for i,r in libs.iterrows():
    subset=fits[fits.bam.eq(r.bam)].set_index("model")
    a.plot(subset.loc[models,"predicted"],[i]*4,color="0.85",lw=.8,zorder=1)
    for model,color,mark in zip(models,colors,["s","v","o","^"]):
        a.scatter(subset.loc[model,"predicted"],i,color=color,marker=mark,s=25,label=model if i==0 else None)
    a.plot(r.observed,i,marker="|",color="black",ms=12,label="Junction counts" if i==0 else None)
a.set_yticks(range(8),[f"{r.tissue.capitalize()} E{r.age:g}  {r.bam[-3:]}" for r in libs.itertuples()])
a.invert_yaxis()
a.set(xlim=(0,100),xlabel="C2 among C and C2 (%)",title="a   Within-library estimates")
a.legend(fontsize=7,ncol=2,loc="upper center",bbox_to_anchor=(.45,-.18),frameon=False)
for i,r in libs.iterrows():
    v=scores[scores.bam.eq(r.bam)].set_index("model").brier
    b.plot([0,1,2],v[["CLS C and C2","CLS all","Training junctions"]],color="#16726c" if r.tissue=="liver" else "#80598e",alpha=.7,marker="o",ms=3)
b.set(xticks=[0,1,2],xticklabels=["Six C/C2\nmodels","All 19\nmodels","Training\njunctions"],ylabel="Held-out Brier score",title="b   Prediction of junction reads")
for i,r in libs.iterrows():
    peer = peers.set_index("bam_target").loc[r.bam]
    difference = peer.junction_error - peer.six_error
    c.plot([0,difference],[i,i],color="0.7",lw=1)
    c.scatter(difference,i,color="#16726c" if r.tissue=="liver" else "#80598e",s=27)
c.axvline(0,color="0.45",lw=.8,zorder=0)
c.set(yticks=range(8),yticklabels=[r.bam[-3:] for r in libs.itertuples()],
      xlabel="Reduction in absolute error\nvs. source junctions (points)",
      title="c   Between specimens")
c.invert_yaxis()
for ax in (a,b,c):
    ax.spines[["right","top"]].set_visible(False)
for extension in ("svg","pdf"):
    fig.savefig(root/(stem+"_figure."+extension))
