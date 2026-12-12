"""Fetal Dlk1 read-position and junction diagnostics."""
from revision_figures import *

def main():
    b=read('fetal_position_bins.tsv')
    scores=read('fetal_position_scores.tsv')
    models=['M21','M21+mapped_A','free_both','free_both+mapped_A']
    labels=['M21','M21 + A','Crossed','Crossed + A']
    colors=[GRAY,'#7c68a3',RUST,TEAL]
    fig,ax=plt.subplots(2,2,figsize=(7.1,5.6),layout='constrained')
    for s,t,letter in zip(ax[0],['forebrain','liver'],'ab'):
        title(s,letter,t.capitalize()+' terminal read starts')
        v=b[(b.tissue==t)&(b.model.isin(models))]
        zoom=s.inset_axes([.46,.32,.49,.32]);zoom.tick_params(labelsize=6,pad=1)
        zoom.set_title('Distal sequence',fontsize=7,pad=1)
        for model,c,label in [('M21','black','Observed'),('free_both',RUST,'Crossed'),('free_both+mapped_A',TEAL,'Crossed + A')]:
            field='observed' if label=='Observed' else 'expected'
            p=v[v.model==model].pivot(index='bam',columns='start',values=field)
            y=p.div(p.sum(axis=1),axis=0).mean()*100
            x=(p.columns-109460117)/1000
            edges=np.r_[x,3.120]
            for panel in [s,zoom]:panel.stairs(y,edges,baseline=None,color=c,label=label,lw=1.3)
        zoom.set(xlim=(1,3.12),ylim=(0,2),xticks=[1,2,3],yticks=[0,1,2])
        s.set(xlabel='Read-start offset from C2 acceptor (kb)',ylabel='Terminal reads per bin (%)')
        s.set_xlim(-.02,3.15);s.legend(frameon=False,fontsize=7)
    for s,metric,letter,label in zip(ax[1],['route_error','tv'],'cd',['C2 junction error (pp)','Terminal distribution error (pp)']):
        title(s,letter,label)
        v=scores.pivot(index='bam',columns='model',values=metric)[models]
        for _,row in v.iterrows():s.plot(range(4),row,color='#a3a6a8',lw=.8,alpha=.8)
        s.scatter(range(4),v.mean(),c=colors,s=32,zorder=3,edgecolors='white',linewidths=.6)
        s.set(xticks=range(4),xticklabels=labels,ylabel='Percentage points');s.tick_params(axis='x',labelrotation=17,labelsize=7)
    save(fig,'Dlk1',8)
if __name__=='__main__':main()
