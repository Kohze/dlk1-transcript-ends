from revision_figures import *
def main():
    fig,ax=plt.subplots(2,2,figsize=(7.1,5.75),layout='constrained')
    s=ax[0,0];title(s,'a','Predictions in held-out libraries')
    v=read('fetal_terminal_transfer_scores.tsv')
    names=['M21','free_both','free_both+mapped_A','empirical']
    for off,p,label,col in [(-.1,'other_tissue','Other tissue',RUST),(.1,'same_tissue_other_age','Same tissue, other age',TEAL)]:
        q=v[v.protocol==p].pivot(index='bam',columns='model',values='tv')[names]
        for j,k in enumerate(names):
            s.scatter(j+off+np.linspace(-.035,.035,len(q)),q[k],color=col,s=9,alpha=.4)
        s.plot(np.arange(4)+off,q.mean(),color=col,marker='o',ms=3,label=label)
    s.set(xticks=range(4),xticklabels=['M21','Crossed','Crossed + A','Empirical'],ylabel='Terminal distribution error (pp)');s.tick_params(axis='x',labelsize=7);s.legend(frameon=False,fontsize=7)
    s=ax[0,1];title(s,'b','Terminal coverage in fetal organs')
    d=read('fetal_terminal_external_samples.tsv');emb=d[(d.phase=='embryo')&(d.proximal>=5)]
    order=emb.groupby('tissue').ratio.median().sort_values().index
    for j,k in enumerate(order):
        v=emb[emb.tissue==k].sort_values('external_id');s.scatter(v.ratio,j+np.linspace(-.19,.19,len(v)),color=TEAL if 'brain' in k else '#87909b',s=7,alpha=.68)
    s.set(yticks=range(len(order)),yticklabels=[f'{t} (n={sum(emb.tissue==t)})' for t in order],xscale='log',xlabel='Distal / proximal mean base coverage');s.tick_params(axis='y',labelsize=7)
    s=ax[1,0];title(s,'c','Coverage along the terminal exon')
    bins=read('fetal_terminal_external_bins.tsv.gz').merge(d[['external_id','tissue','age','proximal']],on='external_id')
    bins['relative']=bins.base_sum/(bins.end-bins.start)/bins.proximal
    for age,col,ls in [('P0',RUST,'-'),('P3','#c88932','--'),('P14',TEAL,'-'),('P28','#4c7b9b',':'),('P63','#465383','-.')]:
        v=bins[(bins.tissue=='forebrain')&(bins.age==age)]
        q=v.groupby(['start','end']).relative.median().reset_index()
        starts=(q.start-109460117)/1000;s.stairs(q.relative,np.r_[starts,(q.end.iloc[-1]-109460117)/1000],baseline=None,color=col,ls=ls,label=age)
    s.axvspan(0,.264,color='#c4b38e',alpha=.21);s.axvline(.6,ls=':',color=GRAY,lw=.8);s.legend(frameon=False,fontsize=6,ncol=3)
    s.set(xlabel='Position from C2 acceptor (kb)',ylabel='Coverage / proximal mean')
    s=ax[1,1];title(s,'d','Postnatal change at matched exons')
    ctrl=read('fetal_terminal_bias_contrasts.tsv')
    for j,t in enumerate(['forebrain','hindbrain']):
        q=ctrl[ctrl.tissue==t];others=q[q.gene!='Dlk1'].sort_values('gene');s.scatter(j+np.linspace(-.13,.13,len(others)),others.fold,color='#808a99',s=18,alpha=.75)
        s.scatter(j,q[q.gene=='Dlk1'].fold,label='Dlk1' if j==0 else None,color=TEAL,s=39,marker='D')
    s.legend(frameon=False,fontsize=7,loc='center right')
    s.axhline(1,lw=.7,color=GRAY,ls=':');s.set(xticks=[0,1],xticklabels=['Forebrain','Hindbrain'],ylabel='P14 / P0 coverage ratio (fold)',yscale='log',yticks=[1,2,4,8],yticklabels=['1','2','4','8'],xlim=(-.48,1.48))
    save(fig,'Dlk1',9)
if __name__=='__main__':main()
