"""Main figures. All dimensions below are in print points at 158 mm width."""
from init import *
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
src=r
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
def finish(n):
 f.savefig(out/(n+'.pdf'),metadata=dict(Creator='Matplotlib',Author='Robin Gounder and Samuel Schmidt'))
 f.savefig(out/(n+'.png'),dpi=180)
 plt.close(f)
def block(x,y,w,h,c):
 f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,color=c,lw=0,transform=f.transFigure,zorder=-2))

def segment(x,y,x1,y1,color,th=1):
 f.add_artist(Line2D([x/W,x1/W],[1-y/H,1-y1/H],color=color,lw=th,transform=f.transFigure))
def pt(x,y,c,ms=4,m='o'):
 f.add_artist(Line2D([x/W],[1-y/H],marker=m,ms=ms,color=c,mew=0,transform=f.transFigure))
def band(y):segment(2,y,445,y,grid,.7)
start(354)
panel('a',2,10,'CAST A+B fraction by specimen')
panel('b',241,10,'Age contrast by route rule')
t=rd('adrenal_per_sample')
ax=axes(66,33,145,98,'x')
for q in t.itertuples():
 y=7-q.Index;col=teal if not q.adult else rust
 ax.plot([q.lo*100,q.hi*100],[y,y],color=col,lw=1.6);ax.plot(q.CAST_rate*100,y,'o',color=col,ms=4)
ax.set_yticks(range(8),[('2 mo' if u.adult else 'P4')+('  M' if u.male else '  F') for u in list(t.itertuples())[::-1]])
ax.set(xlim=(69,86),ylim=(-.6,7.6),xticks=[70,75,80,85],xlabel='A+B among six routes (%)')
t=rd('adrenal_bounds')
ax=axes(308,33,130,98,'x')
for i,q in enumerate(t.itertuples()):
 y=3-i
 ax.plot(q.ABshift,y,'o',ms=4.7,color=blue);ax.plot([q.mixLow,q.mixHigh],[y,y],lw=3,color=rust)
ax.set_yticks(range(4),['Short end','Strict','Add B150','Six routes'])
ax.set(xlim=(-9.5,1.5),ylim=(-.6,3.6),xticks=[-9,-6,-3,0],xlabel='Adult minus P4 (points)')
pt(310,23,blue);label(316,23,'Observed',size=7.1);segment(368,23,378,23,rust,2.4);label(382,23,'Mixing bound',size=7.1)
band(173)
panel('c',2,188,'Independent nuclear RNA reads with both CAST markers')
for x1,t1 in [(4,'Sample'),(62,'Route'),(118,'Aligned end'),(201,'Gap'),(234,'A run'),(277,'Medullary'),(345,'Other'),(387,'Genes (2+)')]:
 label(x1,209,t1,grey,7.8,bold=True)
z=pd.read_table(root/'joint.tsv').sort_values('end0')
hits=pd.read_table(root/'marker_hits.tsv')
med=set(pd.read_table(root/'nuclear_markers.tsv').rename(columns={'class':'class_'}).query('class_=="medulla"').gene)
for i,q in enumerate(z.itertuples()):
 y=226+17*i;cle=q.medulla_only and q.tail_ok and q.short
 if cle:block(1,y-7.5,444,15,sea)
 col=teal if cle else ink
 label(4,y,q.spec.replace('A_','').replace('_',' '),col,7.7,bold=cle)
 label(64,y,q.route,col,8,bold=True);label(118,y,f'{q.end0:,}',col,8)
 label(208,y,str(q.offset),col,8,ha='center')
 label(249,y,str(q.runA),col,8,ha='center')
 other=q.cortex+q.stromal+q.immune+q.vascular+q.glia
 for x1,v1,c1 in [(277,q.medulla,teal),(345,other,rust)]:
  if v1:block(x1,y-2.7,.61*v1,5.4,c1)
  label(x1+.61*v1+3,y,str(v1),c1 if v1 else grey,7.7)
 n2=(hits[(hits.file==q.file)&(hits.cell==q.cell)&hits.gene.isin(med)].groupby('gene').umi.nunique()>=2).sum()
 label(408,y,f'{q.medulla_genes} ({n2})',col,8,'center')
label(4,336,'Shading marks short, A-tailed reads with at least three medullary genes and no other panel markers.',grey,7.8)
label(4,347,'Gap counts bases before the A run. Parentheses give medullary genes supported by at least two tags.',grey,7.8)
finish('nuclei')
