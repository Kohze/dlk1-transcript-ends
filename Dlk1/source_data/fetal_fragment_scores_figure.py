"""Compare held-out junction calibration and alignment-position scores across C2 ends."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot(root):
    scores = pd.read_table(root/'fetal_fragment_scores.tsv').query("mode=='replaced'")
    junctions = pd.read_table(root/'fetal_c2_coexistence_end_model_test.tsv')
    junctions = junctions[junctions.model.str.startswith('replaced')].copy()
    junctions['end'] = junctions.model.str[-3:].astype(int)
    info = junctions.drop_duplicates('bam').sort_values(['tissue','age','bam']).set_index('bam')
    groups = scores.groupby(['bam','end'])
    fig = plt.figure(figsize=(7.1,6.6), layout='constrained')
    grid = fig.add_gridspec(2, 2)
    a, b, c = fig.add_subplot(grid[0,0]), fig.add_subplot(grid[0,1]), fig.add_subplot(grid[1,:])
    colors = {'forebrain':'#286e7d','liver':'#99512c'}
    for tissue, g in junctions.groupby('tissue'):
        v=g.pivot(index='bam',columns='end',values='absolute_error')
        for _, row in v.iterrows():
            a.plot(row.index,row,color=colors[tissue],lw=.7,alpha=.45)
        a.plot(v.columns,v.mean(),marker='o',ms=4,color=colors[tissue],label=tissue.capitalize())
    a.set(xlabel='C2 end (mm10 coordinate offset)',ylabel='Junction-share error (percentage points)',xticks=[381,446,499,622])
    a.legend(frameon=False,fontsize=7)
    for col,marker,fill,dy in [('log_score','o','white',-.12),('log_score_background_10','s',None,.12)]:
        total=groups[col].sum().unstack()
        gain=(total.iloc[:,-1]-total.iloc[:,0])/groups.scored.sum().unstack().iloc[:,0]*1000
        for j,(bam,row) in enumerate(info.iterrows()):
            color=colors[row.tissue]
            b.scatter(gain[bam],j+dy,marker=marker,s=20,facecolor=fill or color,edgecolor=color)
    b.axvline(0,color='.45',lw=.8)
    b.set(yticks=range(len(info)),yticklabels=[f'{r.tissue.capitalize()} E{r.age:g}  {i[-3:]}' for i,r in info.iterrows()],
          xlabel='Log-score gain per 1,000 reads\n(brain-supported minus shortest end)')
    b.invert_yaxis()
    for ax,title in [(a,'a   Junction prediction'),(b,'b   Fragment-position prediction')]:
        ax.set_title(title,loc='left',size=9,weight='bold')
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    components = pd.read_table(root/'fetal_fragment_score_components.tsv')
    totals = components.groupby(['bam','end']).log_score.sum()
    np.testing.assert_allclose(totals, groups.log_score_background_10.sum().reindex(totals.index))
    logs = components.groupby(['bam','category','end']).log_score.sum().unstack()
    gains = (logs[109460622] - logs[109460381]).unstack()
    gains = gains.loc[info.index].div(groups.scored.sum().unstack()[109460622], axis=0)*1000
    columns = ['C2 junction','Other junctions','Other contiguous','Terminal through 381','Terminal 382-622','Terminal beyond 622']
    matrix = gains.loc[info.index, columns].to_numpy()
    limit = np.abs(matrix).max()
    c.imshow(matrix, cmap='RdBu', vmin=-limit, vmax=limit, aspect='auto')
    for (row,col), value in np.ndenumerate(matrix):
        c.text(col,row,f'{value:.2f}',ha='center',va='center',fontsize=8,
               color='white' if abs(value)>.55*limit else 'black')
    c.set_yticks(range(len(info)),[f'{r.tissue.capitalize()} E{r.age:g}  {i[-3:]}' for i,r in info.iterrows()],fontsize=8)
    c.set_xticks(range(6),['C2 splice','Other splice','Other\ncontiguous','Terminal\nend <=381','Terminal\nend 382-622','Terminal\nend >622'],fontsize=8)
    c.set_title('c   Contribution to log-score gain per 1,000 reads',loc='left',size=9,weight='bold')
    for ext in ['pdf','svg']:
        fig.savefig(root/f'fetal_fragment_scores_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':
    plot(Path(__file__).resolve().parent)
