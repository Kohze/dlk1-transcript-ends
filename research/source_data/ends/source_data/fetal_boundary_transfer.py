"""Select one of six C2 boundaries on one tissue, then score that boundary in the other."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
models = pd.read_table(root/'fetal_neural_boundary_end_model_test.tsv')
models = models[models.model.str.startswith('replaced_')].copy()
models['end'] = models.model.str.removeprefix('replaced_').astype(int)
scores = pd.read_table(root/'fetal_neural_boundary_scores.tsv').query("mode == 'replaced'")
assert scores.groupby(['bam','end']).fold.nunique().eq(5).all()
scores = scores.groupby(['bam','end']).sum(numeric_only=True).reset_index()
data = models.merge(scores, on=['bam','end'], validate='one_to_one')
assert len(data)==48 and data.groupby('bam').scored.nunique().eq(1).all()
alignment = ['log_score','log_score_background_1','log_score_background_10','log_score_background_50']
for metric in alignment:
    data[metric] = -1000*data[metric]/data.scored
records = []
for metric in ['absolute_error','heldout_logloss',*alignment]:
    values = data.pivot(index=['tissue','age','bam'], columns='end', values=metric)
    for training, target in [('liver','forebrain'),('forebrain','liver')]:
        train = values.loc[training]
        test = values.loc[target]
        for age in ['both',12.5,15.5]:
            selection = train if age == 'both' else train.loc[[age]]
            # The age-restricted transfer also leaves out the discovery age in testing.
            evaluation = test if age == 'both' else test.loc[test.index.get_level_values('age') != age]
            end = selection.mean().idxmin()
            best = evaluation.mean().idxmin()
            for (target_age,bam), row in evaluation.iterrows():
                records.append(dict(metric=metric, training=training, training_age=age, target=target,
                                    target_age=target_age,bam=bam,selected=end,target_group_best=best,
                                    target_library_best=row.idxmin(),loss=row[end],
                                    excess_over_library_best=row[end]-row.min(),
                                    excess_over_group_best=row[end]-row[best]))
out = pd.DataFrame(records)
out.to_csv(root/'fetal_boundary_transfer.tsv',sep='\t',index=False)
for age,group in out.groupby(out.training_age.eq('both')):
    print('both ages in training',age)
    print(group.groupby('metric').apply(lambda d: pd.Series(dict(
        targets=len(d),group_optimal=(d.selected==d.target_group_best).sum(),
        library_optimal=(d.selected==d.target_library_best).sum(),
        excess=d.excess_over_library_best.mean()))).round(4))
