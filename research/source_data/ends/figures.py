"""Main figures. All dimensions below are in print points at 158 mm width."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib import ticker
import pandas as pd
import numpy as np
from itertools import combinations
root=Path(__file__).resolve().parent
src=root/'source_data'
out=root/'figures'
out.mkdir(exist_ok=True)
data=out/'values'
data.mkdir(exist_ok=True)
def rd(n):return pd.read_table(src/(n+'.tsv'))
def write(a,n):
    a.to_csv(data/(n+'.tsv'),sep='\t',float_format='%.12g',index=False,lineterminator='\n')
ink='#142c40';grey='#526677';line='#a2b3c0';grid='#d9e3e9'
teal='#00786d';blue='#285a9f';rust='#b84b1e';plum='#764c91';sea='#e5f4f1'
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':8,
    'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':grey,
    'axes.linewidth':.55,'xtick.major.size':2.5,'ytick.major.size':2.5,
    'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.pad':3,'ytick.major.pad':3,
    'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'dlk1-final','axes.unicode_minus':True,
    'savefig.facecolor':'white','mathtext.fontset':'dejavusans','lines.solid_capstyle':'round'})
W=158*72/25.4
def start(height):
    global f,H,checked
    H=height
    f=plt.figure(figsize=(W/72,H/72),dpi=144)
    checked=[]
def label(x,y,t,col=ink,size=8,ha='left',bold=False,**kw):
    return f.text(x/W,1-y/H,t,va='center',ha=ha,fontsize=size,color=col,weight='bold' if bold else 'normal',**kw)
def panel(letter,x,y,t):
    label(x,y-.8,letter,size=11.4,bold=True)
    label(x+14,y,t,size=9.4,bold=True)
def key(x,y,text,col,m='o',ls='-',fill=True):
    f.add_artist(Line2D([x/W,(x+6)/W,(x+12)/W],[1-y/H]*3,marker=m,markevery=[1],ms=4.2,
                        lw=1.1,color=col,ls=ls,mfc=col if fill else 'white',mew=.9,transform=f.transFigure))
    label(x+16,y,text,size=7.8,col=col)
def axes(x,y,w,h,gr='y'):
    a=f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
    a.set_axisbelow(True)
    if gr:a.grid(axis=gr,color=grid,lw=.5)
    return a
def canvas(x,y,w,h,x0=0,x1=None):
    a=axes(x,y,w,h,None);a.set(xlim=(x0,w if x1 is None else x1),ylim=(h,0));a.axis('off');return a
def dot(a,x,y,c,m='o',size=4,solid=True,ident=None,layer=5):
    assert np.isfinite(x) and np.isfinite(y)
    z=a.plot(x,y,marker=m,ls='none',mec=c,mfc=c if solid else 'white',ms=size,mew=.85,zorder=layer)[0]
    if ident:
        z.set_gid('point-'+ident)
        checked.append((a,x,y,size,ident))
def save(i):
    f.canvas.draw()
    ids=set()
    for a,x,y,sz,uid in checked:
        assert uid not in ids,uid
        ids.add(uid)
        for t,lims,length in [(x,a.get_xlim(),a.bbox.width),(y,a.get_ylim(),a.bbox.height)]:
            assert min(lims)<=t<=max(lims),uid
        xp,yp=a.transData.transform((x,y))
        r=sz*f.dpi/144
        assert a.bbox.contains(xp-r,yp-r) and a.bbox.contains(xp+r,yp+r),('clipped',uid)
    for o in f.findobj(mpl.text.Text):
        if not o.get_visible() or not o.get_text():continue
        b=o.get_window_extent()
        assert b.x0>=-1 and b.y0>=-1 and b.x1<=f.bbox.x1+1 and b.y1<=f.bbox.y1+1,(i,o,b)
    for ext in ['pdf','svg','png']:
        meta={'Creator':'Robin Gounder and Samuel Schmidt'}
        if ext=='pdf':meta.update(CreationDate=None,ModDate=None)
        if ext=='svg':meta.update(Date=None)
        f.savefig(out/f'figure{i}.{ext}',dpi=600,metadata=meta)
    plt.close(f)
    print('Figure',i,len(ids),'individually keyed observations checked')
import sys,runpy,re
from unittest.mock import patch
from matplotlib.figure import Figure
sys.path.insert(0,str(src))
want=lambda i:len(sys.argv)==1 or str(i) in sys.argv
def collect(fn,i):
    found=[]
    to_csv=pd.DataFrame.to_csv
    def redirect(df,filename,*a,**k):
        return to_csv(df,data/Path(filename).name,*a,**k)
    with patch.object(Figure,'savefig',lambda fig,*a,**k:found.append(fig)),patch.object(pd.DataFrame,'to_csv',redirect),patch.object(plt,'close',lambda *a:None):
        fn()
    if i in ('E1','E4'):
        assert len(set(found))==2
        k=0 if i=='E1' else -1
        plt.close(found[-1-k])
        return found[k]
    assert len(set(found))==1
    return found[0]
def overview():
    start(409)
    panel('a',1,7,'Transcript structures on one genomic scale')
    z=rd('lead_dlk1_exon_chains').set_index('form')
    exact=rd('fetal_liver_cls_full_chain_reads').query("exact_transcript_and_tail and platform=='pacBioSII-Cshl'")
    assert exact.groupby('route').size().to_dict()=={'C':3,'C2':8}
    assert exact.start.nunique()==exact.end.nunique()==1
    write(exact,'1a_liver')
    a=axes(65,24,375,49,None)
    a.set(xlim=(0,10.48),ylim=(-.6,3.55),xticks=np.arange(0,11,2),yticks=[3,2,1,0],yticklabels=['M21  C','M21  C2','Liver  C  (3)','Liver  C2  (8)'],xlabel='Position from mm10 chr12:109,453,000 (kb)')
    a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
    kb=lambda x:(int(x)-109453000)/1000
    end=kb(exact.end.iloc[0]);a.axvspan(end,10.336,color=sea)
    a.axvline(end,ls=':',lw=.9,color=ink)
    a.text(end,3.7,'Shared liver end',ha='center',fontsize=7.6)
    for j,k in enumerate(['C','C2']*2):
        exon=[list(map(kb,row.split('-'))) for row in z.loc[k].exons1.split(',')]
        if j>1:exon[0][0]=kb(exact.start.iloc[0]+1);exon[-1][1]=end
        y=3-j;c=teal if k=='C2' else rust
        a.plot([exon[0][0],exon[-1][1]],[y,y],lw=.9,color=c)
        for l,r in exon:a.add_patch(Rectangle((l,y-.26),r-l,.52,color=c,lw=.4))
    panel('b',1,115,'Matched prenatal specimens')
    panel('c',225,115,'End models in eight libraries')
    key(20,131,'≥20 reads (110)',teal,ls='');key(111,131,'<20 reads (22)',rust,ls='',fill=False)
    key(270,131,'M21',rust);key(333,131,'M39',teal,'s')
    a=axes(38,146,164,101,'both')
    a.set(xlim=(-4,104),ylim=(-5,106),xticks=[0,25,50,75,100],yticks=[0,25,50,75,100],xlabel='M21 C2 share (%)',ylabel='Junction C2 share (%)')
    a.add_patch(Rectangle((0,50),50,50,fc=sea,ec='none',zorder=-1))
    a.plot([0,100],[0,100],ls=':',color=grey,lw=.8)
    q=rd('dlk1_prenatal_inventory_audit')
    write(q,'1b_specimens')
    assert len(q)==132 and q.lead_eligible.sum()==110
    for r in q.itertuples():
        ok=r.lead_eligible
        a.scatter(r.M21_pct,r.junction_pct,color=teal if ok else 'none',linewidths=.25 if ok else .85,edgecolor='white' if ok else rust,s=13 if ok else 18,alpha=.72 if ok else 1,zorder=3)
        checked.append((a,r.M21_pct,r.junction_pct,4.3,r.biosample))
    x,y=q[q.lead_eligible][['M21_pct','junction_pct']].median()
    a.plot(x,y,'+',mew=1.3,ms=9,color=ink,zorder=5)
    a.text(3,9,'Medians  %.1f%%, %.1f%%'%(x,y),size=7.3,weight='bold')
    a=axes(265,146,174,101)
    a.set(xlim=(-.28,3.34),ylim=(-5,101),xticks=range(4),xticklabels=['Native','Brain end','Short end','Six CLS'],ylabel='Absolute error (pp)',yticks=np.arange(0,101,20))
    z=rd('lead_dlk1_fetal_models')
    for j,(release,col,marker,file) in enumerate([('M21',rust,'o','fetal_m21_six_cls_end_model_test'),('M39',teal,'s','fetal_liver_cls_benchmark_end_model_test')]):
        v=rd(file)
        if j:v=v[v.model=='CLS C and C2']
        y=z.pivot(index='bam',columns='model',values='absolute_error')[[release+'_'+k for k in ['native','C2_109460622','C2_109460381']]]
        y['Six CLS']=v.set_index('bam').absolute_error
        assert y.shape==(8,4) and y.notna().all().all()
        write(y.reset_index(),'1c_'+release)
        xx=np.arange(4)+(.04 if j else -.04)
        a.plot(xx,y.T.values,ls='--',lw=.6,c=col,alpha=.52)
        a.plot(xx,y.mean(),lw=1.65,c=col,marker=marker,ms=4)
        a.text(xx[-1]-.03,y.mean().iloc[-1]+(8 if j else 14),f'{y.mean().iloc[-1]:.1f}',color=col,weight='bold',ha='center')
    for j,title in enumerate(['Neural coverage','CpG protection','C acceptor use']):panel('def'[j],1+151*j,285,title)
    for x,name,col,mark in [(0,'Forebrain',teal,'o'),(68,'Hindbrain',rust,'s'),(161,'Midbrain',blue,'^'),(246,'Hindbrain',rust,'s'),(335,'Heart',plum,'o')]:key(x,301,name,col,mark)
    stages=['P0','P3','P14','P28','P63']
    q=rd('lead_dlk1_neural_coverage')
    write(q,'1d_neural')
    a=axes(31,313,107,79)
    a.set(xlim=(-.51,4.52),ylim=(-.06,1.43),yticks=[0,.4,.8,1.2],xticks=range(5),xticklabels=stages,ylabel='Distal / proximal')
    for j,(tis,col,mk) in enumerate([('forebrain',teal,'o'),('hindbrain',rust,'s')]):
        xx=np.arange(5)+(.12 if j else -.12)
        subset=q[q.tissue==tis]
        assert len(subset)==20-j
        a.plot(xx,subset.groupby('age').ratio.median().loc[stages],lw=1.25,color=col)
        for pos,age in zip(xx,stages):
            sub=subset[subset.age==age].sort_values('ratio')
            for dx,r in zip(np.linspace(-.095,.095,len(sub)),sub.itertuples()):
                dot(a,pos+dx,r.ratio,col,mk,2.4,False,r.external_id)
    z=rd('fetal_fixed_cpg_stages');means=rd('lead_heart_E145_specimens').groupby('assay').percent.mean()
    z=pd.concat([z,pd.DataFrame([dict(tissue='heart',age=14.5,cpg=means['WGBS'],rna=means['RNA'])])])
    z=z[z.tissue.isin(['midbrain','hindbrain','heart'])].sort_values(['tissue','age'])
    assert len(z)==21
    write(z[['tissue','age','cpg','rna']],'1ef_fetal')
    for j,k in enumerate(['cpg','rna']):
        a=axes(184+j*151,313,108,79)
        a.set(xlim=(10,17),ylim=(-1.5,27),yticks=[0,5,10,15,20,25],xticks=[10.5,12.5,14.5,16.5],xticklabels=['E10.5','E12.5','E14.5','E16.5'],ylabel='Protection (%)' if not j else 'C share (%)')
        a.tick_params(axis='x',labelsize=7.2)
        for tis,col,mk in [('midbrain',blue,'^'),('hindbrain',rust,'s'),('heart',plum,'o')]:
            sub=z[z.tissue==tis]
            a.plot(sub.age,sub[k],color=col,lw=1)
            for x,y in zip(sub.age,sub[k]):dot(a,x,y,col,mk,3.3,x!=14.5,f'{k}-{tis}-{x}')
    save(1)
if want(1):overview()
import revision_figures as rf,trajectory_clone_figures as clones,fetal_terminal_figure as ft,fetal_postnatal_figure as fp,fetal_adrenal_end_figure as fa,fetal_dlk1_main_figures as main
jobs={2:rf.dlk,3:clones.clones,4:ft.main,5:lambda:fp.plot(src,root),6:lambda:fa.plot(src,root),7:lambda:main.rna(src,root),8:lambda:main.structure(src,root)}

import fetal_position_figure as positions, render_article_figure as render
def spans():
    raw=pd.read_table(root/'adrenal_molecule_spans.tsv')
    fig,aa=plt.subplots(1,2,figsize=(7,2.85),layout='constrained')
    for a,r,field,col,title,counts in zip(aa,['C','C2'],['after_C_end','before_C2_start'],[rust,teal],['a   Beyond annotated C end','b   Upstream of C2 start'],[(84,88),(451,532)]):
        z=raw[raw.route==r].sort_values('accession')
        assert (z[field].sum(),z.total.sum())==counts
        a.bar(range(1,9),100*z[field]/z.total,width=.67,color=col)
        a.set(xticks=range(1,9),ylim=(0,106),ylabel='Molecules extending (%)',xlabel='Adrenal long-read library')
        a.set_title(title,loc='left')
        for x,y in enumerate(z.total,1):a.text(x,6,str(y),color='white',ha='center',weight='bold')
    fig.savefig(out/'extended2.pdf')
jobs.update({'E1':lambda:runpy.run_path(str(src/'catalog_depth_figures.py')),'E2':spans,'E3':render.genotypes,'E4':lambda:runpy.run_path(str(src/'catalog_depth_figures.py')),'E5':positions.main})
def reporter():
    runpy.run_path(str(src/'verify_reporter_ends.py'),run_name='__main__')
    entries=[('Mouse',261,547,2974),('Human',226,3109,3327)]
    write(pd.DataFrame(entries,columns=['species','proximal','core','distal']),'4e_reporter')
    f.text(.012,.205,'e   miR-329 reporter sites relative to RNA ends',weight='bold',size=9.6,color=ink)
    a=f.add_axes([.138,.058,.824,.119]);a.set_in_layout(False)
    a.set(xlim=(0,3520),ylim=(-.57,1.56),yticks=[0,1],yticklabels=['Human','Mouse'],xticks=[0,1000,2000,3000],xlabel='Nucleotides from stop codon')
    a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
    for j,(species,p,c,d) in enumerate(entries):
        y=1-j
        a.plot([0,d],[y,y],color=line,lw=2)
        a.plot([0,p],[y,y],color=teal,lw=2.7)
        a.plot(p,y,'|',color=teal,mew=1.6,ms=8,label=None if j else 'Proximal end')
        a.plot(c,y,'o',color=rust,ms=5,label=None if j else 'Reporter core')
        a.plot(d,y,'o',mfc='white',mec=ink,ms=5,label=None if j else 'Distal end')
        for x,col,dy in [(p,teal,.29),(c,rust,-.29),(d,ink,.29)]:a.text(x,y+dy,f'{x:,}',color=col,ha='center',va='center',size=8)
    a.legend(frameon=False,loc='upper center',ncol=3,fontsize=7.6,handletextpad=.1,columnspacing=1.1,bbox_to_anchor=(.51,1.22))

def native(i,fn):
    global f
    f=collect(fn,i)
    lead='reporter' in globals()
    aa=f.axes
    if lead:
        sizes={2:(6.85,6.85),3:(6.8,5.7),4:(6.93,6.93),5:(7,6.75),6:(7.05,7),7:(7.5,3.35),8:(7.5,5.5),'E1':(6.7,2.75),'E2':(6.7,2.7),'E3':(6.7,2.75),'E4':(6.55,3.05),'E5':(7.1,5.9)}
        if i==2:
            aa[3].set_xlim(-.48,1.48)
            for item in aa[3].collections:
                if isinstance(item,mpl.collections.PathCollection):item.set_sizes([10])
        if i==4:
            aa[2].set_ylim(top=2.6)
            aa[2].legend(frameon=False,ncol=3,loc='upper left',columnspacing=.9,fontsize=7.4)
        if i==5:
            aa[5].legend(frameon=False,loc='center right',fontsize=7.6)
            aa[2].set(xlim=(-2,102),ylim=(-3,104))
        if i==6:
            aa[1].set_ylim(7.7,-1.28)
            a=aa[0]
            a.set(xlim=(350,805),ylim=(-.24,2.88),xticks=[400,500,600,700,800])
            for obj in list(a.collections):
                seg=obj.get_segments()
                if len(seg)==1 and seg[0][0,1]==seg[0][1,1]:
                    y=seg[0][0,1];obj.set_segments([[(350,y),(805,y)]])
                else:
                    xx=[s[0,0] for s in seg]
                    a.scatter(xx,[seg[0][0,1]-.085]*len(xx),marker='|',s=9,linewidths=.65,color=obj.get_colors()[0])
            aa[1].set_title('b   Later-window reads by specimen',loc='left')
        if i==7:
            for a in aa[1:]:a.set_xlim(-.35,2.35)
        if i==8:
            for a in aa[3:]:a.margins(x=.09,y=.09)
        if i in ('E1','E3'):
            titles=['Library retention','C2 estimates'] if i=='E1' else ['Gene abundance','Junction usage']
            for j,a in enumerate(aa):
                for t in list(a.texts):t.remove()
                a.set_title('ab'[j]+'   '+titles[j],loc='left')
                if i=='E1':a.set_xticks([10,20,50,100])
        if i=='E4':
            aa[0].set_ylim(42,102)
            aa[0].set_title('Lower 95% Wilson bounds across 110 specimens',loc='left')
    else:
        sizes={3:(6.95,4.96),4:(6.9,3.6),5:(7.3,5.9),6:(7.1,4.95)}
        if i==4:
            aa[0].set_ylim(66,101)
            # Separate the two markers at E18.5 without altering either day or percentage.
            aa[0].lines[1].set_markerfacecolor('none')
            aa[0].lines[1].set_markersize(6)
            aa[0].lines[0].set_markersize(3.6)
            for a in aa:a.margins(x=.07)
        if i==6:
            aa[0].set_xticks([10.5,12.5,14.5,16.5,18.5])
            aa[0].tick_params(axis='x',rotation=0)
    f.set_size_inches(*sizes[i])
    f.set_layout_engine('constrained',w_pad=.055,h_pad=.073,wspace=.048,hspace=.055,rect=(0,.226,1,.774) if lead and i==4 else (0,0,1,1))
    for j,a in enumerate(aa):
        a.set_axisbelow(True)
        a.spines[['top','right']].set_visible(False)
        for sp in a.spines.values():sp.set(color=line,linewidth=.7)
        if a.axison and not ((lead and (i,j) in [(2,0),(5,4),(6,0)]) or (not lead and (i,j) in [(5,2),(6,2)])):
            direction='x' if (lead and (i,j) in [(2,2),(2,4),(2,5),(3,0),(4,1),(5,0),(5,1),(6,1),(6,2)]) or (not lead and (i,j)==(5,3)) else 'y'
            a.grid(axis=direction,linewidth=.45,color=grid)
        t=a.get_title(loc='left') or a.get_title()
        t=re.sub(r'^\(?([a-f])\)?\s+',r'\1   ',t)
        if t:
            a.set_title('')
            a.set_title(t,loc='left',size=9.45 if len(t)<30 else 9.05,color=ink,weight='bold',pad=18 if not lead and i==3 else 7)
        if not lead and i==3:
            for bar in a.patches:bar.set_facecolor('#8ebebd')
        for t in a.get_xticklabels()+a.get_yticklabels():t.set_fontsize(8)
        for t in [a.xaxis.label,a.yaxis.label]:t.set_size(8.65)
    for t in f.findobj(mpl.text.Text):
        t.set_fontfamily(['Arial','DejaVu Sans'])
        t.set_fontsize(max(7.5,t.get_fontsize()))
        if t.get_color() in ('k','black','#000000'):t.set_color(ink)
    if lead and i==4:reporter()
    f.canvas.draw()
    rows=[]
    for j,a in enumerate(f.axes):
        series=0
        def add(kind,xy):
            nonlocal series
            series+=1
            for k,(x,y) in enumerate(xy):
                if not np.isfinite(x+y):continue
                xx,yy=a.transData.transform((x,y))
                ok=a.bbox.padded(.05).contains(xx,yy)
                rows.append([chr(97+j),kind,series,k,x,y,ok])
        for obj in a.lines:
            if obj.get_transform()==a.transData:add('line',obj.get_xydata())
        for obj in a.collections:
            if isinstance(obj,mpl.collections.PathCollection):add('marker',obj.get_offsets())
            if isinstance(obj,mpl.collections.LineCollection):
                for xy in obj.get_segments():add('segment',xy)
        for obj in a.patches:
            if isinstance(obj,Rectangle) and obj.get_data_transform()==a.transData:add('bar',[(obj.get_x()+obj.get_width()/2,obj.get_y()+obj.get_height())])
            if hasattr(obj,'get_data') and type(obj).__name__=='StepPatch':
                ds=obj.get_data();add('step',list(zip(ds.edges,ds.values)))
    tab=pd.DataFrame(rows,columns=['panel','type','series','index','x','y','inside'])
    write(tab,str(i)+'_coordinates')
    miss=tab.loc[~tab.inside]
    assert not len(miss),(i,'OUTSIDE',len(miss),miss.head(5).to_string(index=False))
    for ext in ['pdf','svg','png']:
        kw={'Creator':'Robin Gounder and Samuel Schmidt'}
        if ext=='pdf':kw.update(CreationDate=None,ModDate=None)
        if ext=='svg':kw.update(Date=None)
        f.savefig(out/f'figure{i}.{ext}',dpi=600,metadata=kw,bbox_inches='tight',pad_inches=.05)
    print(i,len(tab),'coordinates')
    plt.close(f)
for i,fn in jobs.items():
    if want(i):
        with mpl.rc_context():native(i,fn)

