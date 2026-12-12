"""Compare the read-level evidence for splice-to-end coupling within and beyond the proximal region."""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

def plot(folder,output):
    raw=pd.read_table(folder/'fetal_adrenal_raw_ends.tsv.gz')
    counts=pd.read_table(folder/'fetal_adrenal_site_counts.tsv')
    estimates=pd.read_table(folder/'fetal_adrenal_site_estimates.tsv')
    blocks=pd.read_table(folder/'fetal_adrenal_distal_blocks.tsv')
    p7=pd.read_table(folder/'fetal_postnatal_p7_reads.tsv')
    embryo=pd.read_table(folder/'fetal_postnatal_encode_linkage.tsv.gz')
    fig=plt.figure(figsize=(7.3,7.4),layout='constrained')
    axes=fig.subplot_mosaic([['a','b'],['c','d'],['e','f']])
    density,specimen,sensitivity,geometry,cdf,shift=axes.values()
    raw=raw[raw.outer_agrees & (raw.route==raw.route24)]
    embryo=embryo[embryo.file.eq('ENCFF684SJA') & embryo.outer_agrees & embryo.route.eq(embryo.route24)]
    for j,(label,frame,col) in enumerate([('Adrenal',raw,'#326e70'),('Embryonic brain',embryo,'#725787'),('P7 brain',p7.rename(columns={'end':'end0'}),'#a85836')]):
        q=frame[frame.route.isin(['C','C2'])].end0-109460000
        freq=q.value_counts()/len(q)
        idx=freq.index.to_numpy()
        density.vlines(idx,j,j+.78*freq/freq.max(),color=col,lw=1.3)
        density.hlines(j,578,735,color='.78',lw=.6)
    for x in [638,700]:density.axvline(x,color='.6',ls=':',lw=.8,zorder=-1)
    density.set(xlim=(578,735),yticks=[0,1,2],yticklabels=['Adrenal','Embryonic brain','P7 brain'],xlabel='End offset from chr12:109,460,000 (bp)')
    c=counts.query("width==30 and rule=='strict' and series in ['Adult adrenal','P4 adrenal']").copy()
    spec=c[['series','file']].drop_duplicates().sort_values(['series','file'],ascending=[False,True]).reset_index(drop=True)
    for i,r in enumerate(spec.itertuples()):
        for j,(route,col,mark) in enumerate([('C','#a85836','o'),('C2','#326e70','s')]):
            row=c[(c.file==r.file)&(c.route==route)].iloc[0]
            x=100*row.second/(row['first']+row.second)
            specimen.plot(x,i+.12*(2*j-1),marker=mark,color=col,ms=4)
            specimen.text(22+j*11,i,f'{row.second}/{row["first"]+row.second}',ha='center',va='center',size=6,color=col)
    specimen.axhline(3.5,color='.8',lw=.7)
    specimen.set(yticks=range(8),yticklabels=[('P4 ' if 'P4' in r.series else 'Adult ')+r.file[-3:] for r in spec.itertuples()],ylim=(7.7,-.7),xlim=(-1,38),xticks=[0,5,10,15],xlabel='Reads in later window (%)')
    specimen.legend(handles=[Line2D([],[],marker=m,ls='',color=c,label=l) for m,c,l in [('o','#a85836','C'),('s','#326e70','C2')]],loc='upper center',bbox_to_anchor=(.72,1.04),frameon=False,ncol=2,fontsize=6,borderpad=0,handletextpad=.1,columnspacing=1.4)
    for i,width in enumerate([15,20,25,30]):
        r=estimates.query("series=='All adrenal' and rule=='strict' and width==@width").iloc[0]
        sensitivity.plot([r.lower,r.upper],[i,i],color='#326e70',lw=1.4)
        sensitivity.plot(r.odds,i,'o',color='#326e70',ms=4)
    sensitivity.axvline(1,color='.45',lw=1,ls=':')
    sensitivity.set(xscale='log',yticks=range(4),xticks=[.1,1,10],xticklabels=['0.1','1','10'],yticklabels=['15 bp','20 bp','25 bp','30 bp'],ylabel='Window radius',xlabel='Later-end odds ratio, C versus C2',ylim=(3.6,-.6))
    for (file,route),g in blocks.groupby(['file','route']):
        color={'ENCFF141ZHE':'#996230','ENCFF626SLN':'#735383','ENCFF387GTW':'#326e70'}[file]
        for j,r in enumerate(g.itertuples()):
            geometry.plot(np.array([r.g_start,r.g_end])/1000,np.array([r.q_start,r.q_end])/1000,color=color,lw=2,label=f'{route}, {file[-3:]}' if j==0 else None)
    geometry.set(xlabel='Genomic distance from anchor (kb)',ylabel='Distance along read (kb)')
    geometry.legend(frameon=False,fontsize=7)
    curves=pd.read_table(folder/'fetal_adrenal_end_cdf.tsv').query("rule=='strict'")
    for _,g in curves.groupby('file'):
        cdf.step(g.end0-109460000,100*g.cdf_C_minus_C2,where='post',color='.72',lw=.8)
    mean=curves.groupby('end0').cdf_C_minus_C2.mean()
    cdf.step(mean.index-109460000,100*mean,where='post',color='#326e70',lw=1.8,label='Equal-specimen mean')
    cdf.axhline(0,color='.45',lw=.6,ls=':')
    cdf.set(xlabel='End offset from chr12:109,460,000 (bp)',ylabel='Cumulative difference\n(C minus C2, points)')
    cdf.legend(frameon=False,fontsize=7)
    tested=pd.read_table(folder/'fetal_adrenal_endpoint_shift.tsv')
    for rule,col,marker,label in [('strict','#326e70','o','All strict'),('exact_to_read_end','#a85836','x','Exact to read end')]:
        v=tested[(tested.rule==rule)&(tested.shift_bp.abs()<=3)]
        shift.plot(v.shift_bp,100*v.probability_C_later_after_adjustment,color=col,marker=marker,ms=4,lw=1,label=label)
    shift.axhline(50,color='.55',lw=.8,ls=':')
    shift.set(xticks=range(-3,4),xlabel='Assumed C displacement (bp)',ylabel='Adjusted C-later probability (%)')
    shift.legend(frameon=False,fontsize=6)
    for ax,letter,title in zip(axes.values(),'abcdef',['Read ends in three datasets','Later-window reads by adrenal specimen','Window sensitivity in eight specimens','Adrenal reads reaching the distal end','Cumulative end distributions','Sensitivity to an assumed shift']):
        ax.set_title(f'{letter}   {title}',loc='left',size=9,weight='bold',pad=9)
        ax.tick_params(labelsize=7);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
        ax.spines[['top','right']].set_visible(False)
    for ext in ['pdf','svg']:fig.savefig(output/f'figure_11.{ext}',bbox_inches='tight',pad_inches=.12)
    plt.close(fig)
