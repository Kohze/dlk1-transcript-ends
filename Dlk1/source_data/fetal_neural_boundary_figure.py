"""Plot the same fetal reads scored against six independently motivated C2 model ends."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
j = pd.read_table(root/'fetal_neural_boundary_end_model_test.tsv')
j = j[j.model.str.startswith('replaced')].copy()
j['end'] = j.model.str[-3:].astype(int)
info = j.drop_duplicates('bam').sort_values(['tissue','age','bam']).set_index('bam')
a = pd.read_table(root/'fetal_neural_boundary_scores.tsv').query("mode == 'replaced'").groupby(['bam','end']).sum(numeric_only=True)
scores = (1000*a.log_score_background_10/a.scored).unstack()
scores.columns -= 109460000
errors = j.pivot(index='bam',columns='end',values='absolute_error')
fig, axes = plt.subplots(1,2,figsize=(7.1,3.55),sharey=True,layout='constrained')
for ax, matrix, label in zip(axes, [errors, -scores],['a   Junction-share error (pp)','b   Alignment loss per 1,000 reads']):
    values = matrix.sub(matrix[622],axis=0).loc[info.index]
    limit = np.abs(values.values).max()
    ax.imshow(values,cmap='RdBu_r',vmin=-limit,vmax=limit,aspect='auto')
    for (r,c),v in np.ndenumerate(values.to_numpy()):
        ax.text(c,r,f'{v:.1f}',ha='center',va='center',fontsize=7,color='white' if abs(v)>.57*limit else 'black')
    for r,c in enumerate(values.values.argmin(axis=1)):
        ax.add_patch(plt.Rectangle((c-.47,r-.47),.94,.94,fill=False,lw=1.2,color='black'))
    ax.set_xticks(range(len(values.columns)),values.columns,fontsize=8)
    ax.set_xlabel('Candidate C2 end (mm10 offset)',fontsize=8)
    ax.set_title(label,loc='left',size=9,weight='bold')
axes[0].set_yticks(range(len(info)),[f'{r.tissue.capitalize()} E{r.age:g}  {i[-3:]}' for i,r in info.iterrows()],fontsize=8)
for ext in ['pdf','svg']:
    fig.savefig(root/f'fetal_neural_boundary_figure.{ext}')
