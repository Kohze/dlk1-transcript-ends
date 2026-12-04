"""Fetal and postnatal neural Dlk1 molecules with route and endpoint on the same cDNA."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
TEAL='#137579'; RUST='#a65432'; GRAY='#526175'
def plot(folder,output):
    z=pd.read_table(folder/'fetal_postnatal_encode_linkage.tsv.gz')
    m=pd.read_table(folder/'fetal_postnatal_encode_manifest.tsv')
    z=z.merge(m[['file','biosample','platform','tissue','summary']],on='file',validate='many_to_one')
    p7=pd.read_table(folder/'fetal_postnatal_p7_reads.tsv')
    routes=['A','B','C','C2']
    fig,ax=plt.subplots(3,2,figsize=(7.1,7.1),layout='constrained')
    def title(s,letter,txt):s.set_title(f'({letter})  {txt}',loc='left',size=9,weight='bold')
    s=ax[0,0];title(s,'a','Terminal bases in embryonic brain')
    q=z[(z.file=='ENCFF684SJA') & z.route.isin(routes)].sort_values('read')
    for j,k in enumerate(routes):
        u=q[q.route==k]; col=np.where(u.tail_As>=8,TEAL,'#bbbbbe')
        s.scatter(u.end0-109460000,j+np.linspace(-.19,.19,len(u)),s=15,c=col,linewidths=.3,edgecolors='white',alpha=.9)
    for x,col in [(381,RUST),(622,TEAL)]:s.axvline(x,ls=':',lw=.85,color=col)
    s.set(yticks=range(4),yticklabels=[f'{k} (n={sum(q.route==k)})' for k in routes],xlim=(365,715),xlabel='End offset from chr12:109,460,000 (bp)',ylabel='Splice form')
    s=ax[0,1];title(s,'b','C2 cDNAs across libraries')
    x=z[(z.tissue=='brain') & (z.route=='C2')].copy()
    series=[('Fetal PacBio',x[x.platform.str.contains('Sequel')].end0),('Fetal ONT',x[x.platform.str.contains('MinION')].end0),('P7 PacBio',p7[p7.route=='C2'].end)]
    for j,(label,vals) in enumerate(series):
        s.scatter(vals-109460000,j+np.linspace(-.18,.18,len(vals)),s=18,alpha=.7,color=[TEAL,'#655881',RUST][j],linewidths=.3,edgecolors='white')
    s.axvline(622,ls=':',color=GRAY,lw=.85);s.set(yticks=range(3),yticklabels=[f'{label} (n={len(v)})' for label,v in series],xlabel='End offset from chr12:109,460,000 (bp)')
    s=ax[1,0];title(s,'c','Known-input reconstruction')
    bench=pd.read_table(folder/'fetal_postnatal_fragment_benchmark.tsv')
    s.plot([0,100],[0,100],ls=':',lw=.8,color=GRAY)
    for model,ends,label,color,style in [('M21','observed','M21',RUST,'-'),('M21','C2_native','M21, C2 end extended','#655881','--'),('crossed','observed','Crossed ends',TEAL,'-')]:
        v=bench[(bench.structure==ends)&(bench.catalogue==model)].sort_values('true_share')
        s.plot(v.true_share*100,v.predicted*100,label=label,color=color,ls=style,lw=1.5)
        pt=v[np.isclose(v.true_share,14/18)]
        s.scatter(pt.true_share*100,pt.predicted*100,color=color,s=17)
    s.set(xlabel='Input C2 among C and C2 (%)',ylabel='Estimated C2 (%)',xlim=(0,100),ylim=(0,100))
    s.legend(frameon=False,fontsize=6,loc='upper left')
    s=ax[1,1];title(s,'d','Two A forms in one P14 cortex')
    v=z[(z.file=='ENCFF468KWN')&(z.route=='A')].sort_values('end0')
    assert len(v)==2
    allele=pd.read_table(folder/'fetal_postnatal_encode_alleles.tsv.gz')
    for j,r in enumerate(v.itertuples()):
        s.hlines(j,0,(r.end0-109459606)/1000,color=GRAY,lw=2)
        calls=allele[(allele.file==r.file)&(allele.read==r.read)&(allele.allele=='CAST')]
        s.scatter((calls.pos0-109459606)/1000,np.repeat(j,len(calls)),s=19,color=RUST,zorder=3)
    s.set(yticks=[0,1],yticklabels=['Proximal','Distal'],ylim=(-.5,1.55),xlabel='Position in retained terminal exon (kb)')
    s=ax[2,0];title(s,'e','Splice forms within cell barcodes')
    cell=pd.read_table(folder/'fetal_postnatal_cell_pair.tsv')
    from matplotlib.patches import Rectangle
    cell=cell.sort_values(['sample','route'])
    for j,r in enumerate(cell.itertuples()):
        exons=[v.split('_') for v in r.exons.split(';%;') if v]
        end=int(exons[-1][2]);s.hlines(j,606,end-109459000,lw=.8,color=GRAY)
        for _,raw_a,raw_b,_ in exons:
            a=max(109459606,int(raw_a)-1);b=int(raw_b)
            if a<b:s.add_patch(Rectangle((a-109459000,j-.08),b-a,.16,fc=GRAY if r.route=='A' else TEAL))
    s.axvline(1622,color=GRAY,ls=':',lw=.8)
    s.axhline(1.5,color='.85',lw=.6)
    s.set(yticks=range(4),yticklabels=['P21 HIPP A','P21 HIPP C2','P56 STRI A','P56 STRI C2'],ylim=(-.45,3.45),xlim=(575,1710),xlabel='Position from chr12:109,459,000 (bp)')
    s=ax[2,1];title(s,'f','Read length and library sensitivity')
    sens=pd.read_table(folder/'fetal_postnatal_length_sensitivity.tsv')
    for model,color,mark in [('M21',RUST,'o'),('crossed',TEAL,'s')]:
        v=sens[(sens.catalogue==model)&(sens.subset=='pooled')].sort_values('length')
        s.plot(v.length,100*(v.estimate-v.truth),marker=mark,color=color,label=model,lw=1.3,ms=3)
        w=sens[(sens.catalogue==model)&sens.subset.str.startswith('omit_')].copy()
        w['bias']=100*(w.estimate-w.truth)
        ends=w.groupby('length').bias.agg(['min','max'])
        s.fill_between(ends.index,ends['min'],ends['max'],color=color,alpha=.16)
    s.axhline(0,color=GRAY,lw=.75,ls=':');s.set(xticks=[50,75,100,150],xlabel='Simulated read length (nt)',ylabel='Estimate minus input (pp)')
    s.legend(frameon=False,fontsize=7)
    for a in ax.ravel():a.spines[['top','right']].set_visible(False);a.tick_params(labelsize=7)
    for ext in ['pdf','svg']:fig.savefig(output/f'figure_10.{ext}',bbox_inches='tight',pad_inches=.09)
    plt.close(fig)
if __name__=='__main__':
    plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'})
    if HERE.name=='source_data':plot(HERE,HERE.parent)
    else:plot(HERE,HERE.parents[2]/'output/manuscripts/Dlk1')
