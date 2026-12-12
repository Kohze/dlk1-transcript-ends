"""Conditional acceptor usage by donor, exact aligned RNA end and translated exon chain."""
from pathlib import Path
from itertools import product
import json
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
def source(name):
    for folder in (root, root.parent, root.parents[2]/'output/manuscripts/Dlk1/source_data'):
        if (folder/name).is_file():
            return folder/name
    raise FileNotFoundError(name)

records = []
summaries = []
for cohort, table, identifier in [('ENCODE','encode','biosample'),('Cardoso-Moreira','independent','unit')]:
    raw = pd.read_table(source('dlk1_'+table+'_forms.tsv'))
    assert raw[identifier].is_unique
    for cutoff in (10,20,30):
        d = raw[(raw.tissue=='liver') & (raw.C+raw.C2>=cutoff) & (raw.D+raw.D2>=cutoff)].copy()
        d['C_share'] = 100*d.C2/(d.C+d.C2)
        d['D_share'] = 100*d.D2/(d.D+d.D2)
        d['difference'] = d.D_share-d.C_share
        # Conditional on donor and acceptor margins, D (upstream acceptor) has a hypergeometric count.
        null = np.array([1.])
        for r in d.itertuples():
            support = np.arange(min(r.D+r.D2,r.C+r.D)+1)
            pmf = hypergeom.pmf(support,r.C+r.C2+r.D+r.D2,r.C+r.D,r.D+r.D2)
            null = np.convolve(null,pmf)
        assert np.isclose(null.sum(),1)
        p = min(1.,2*min(null[:d.D.sum()+1].sum(),null[d.D.sum():].sum()))
        summaries.append([cohort,cutoff,len(d),sum(d.difference>0),d.difference.median(),d.difference.min(),d.difference.max(),p])
        if cutoff==20:
            rows=d[[identifier,'age','C','C2','D','D2','C_share','D_share','difference']].rename(columns={identifier:'sample'})
            junctions=pd.read_table(source('dlk1_'+table+'_junctions.tsv.gz'))
            junctions=junctions[junctions[identifier].isin(rows['sample']) & junctions.intron_start1.isin([109459833,109459893])]
            by_site=junctions.pivot_table(index=identifier,columns=['intron_start1','intron_end1'],values='reads',aggfunc='sum',fill_value=0)
            for donor,forms in [(109459833,('D','D2')),(109459893,('C','C2'))]:
                for form,site in zip(forms,[109460111,109460117]):
                    np.testing.assert_array_equal(by_site[donor,site],rows.set_index('sample')[form].reindex(by_site.index))
                share=100*by_site[donor,109460117]/by_site[donor].sum(axis=1)
                rows[forms[0]+'_all_archived']=rows['sample'].map(share)
            rows['difference_all_archived']=rows.D_all_archived-rows.C_all_archived
            records.append(rows.assign(cohort=cohort))
results=pd.concat(records,ignore_index=True)
results.to_csv(root/'fetal_donor_acceptor_liver.tsv',sep='\t',index=False)
summary=pd.DataFrame(summaries,columns=['cohort','minimum','libraries','positive','median_pp','min_pp','max_pp','conditional_two_sided_p'])
summary.to_csv(root/'fetal_donor_acceptor_depth.tsv',sep='\t',index=False)
print(summary.to_string(index=False))
raw = pd.read_table(source('fetal_adrenal_raw_ends.tsv.gz'))
assert not raw.duplicated(['file','read']).any()
ends=[]
for accession,g in raw[raw.outer_agrees & raw.upstream_spliced & raw.route.eq(raw.route24)].groupby('file'):
    a=g[g.route=='A'].end0.value_counts()
    assert a.iloc[0]>a.iloc[1]
    site=a.index[0]
    for width in (0,1,5):
        d=g[g.end0.sub(site).abs()<=width].route.value_counts()
        ends.append([accession,site,width,int(a.iloc[0]),d.get('C',0),d.get('C2',0)])
ends=pd.DataFrame(ends,columns=['file','A_modal_end','radius_bp','A_at_mode','C','C2'])
ends.to_csv(root/'fetal_donor_acceptor_shared_ends.tsv',sep='\t',index=False)
print(ends.groupby('radius_bp')[['C','C2']].sum())
# Translate the shared CDS start from RefSeq through the first in-frame stop on each M21 chain.
header,*lines=source('fetal_clone_reference.fa').read_text().splitlines()
assert header=='>mm10 chr12:109452800-109463800 zero-based half-open'
seq=''.join(lines).upper()
refs=json.loads(source('dlk1_mm10_refseq.json').read_text())['ncbiRefSeq']
assert any(r['name'].startswith('NM_') and r['cdsStart']==109453659 for r in refs)
code=dict(zip(map(''.join,product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
proteins={}
for r in pd.read_table(source('dlk1_annotation.tsv')).query("form in ['C','C2']").itertuples():
    exons=[tuple(map(int,v.split('-'))) for v in r.exons1.split(',')]
    dna=''.join(seq[max(a-1,109453659)-109452800:b-109452800] for a,b in exons)
    aa=''.join(code[dna[i:i+3]] for i in range(0,len(dna)-2,3))
    assert aa.startswith('M') and '*' in aa
    proteins[r.form]=aa.split('*')[0]
c,c2=proteins['C'],proteins['C2']
i=c.index('GQAICFT')
assert c[:i]+c[i+2:]==c2 and (len(c),len(c2))==(312,310)
print('C residues',i+1,i+2,c[i:i+2], 'C2 junction',c2[i-4:i+7])
fig,axs=plt.subplots(1,3,figsize=(8,3.35),layout='constrained')
for ax,(label,g),letter in zip(axs[:2],results.groupby('cohort',sort=False),'ab'):
    for row in g.itertuples():ax.plot([0,1],[row.C_share,row.D_share],'-o',color='#547582',alpha=.6,ms=3,lw=.9)
    ax.set(xticks=[0,1],xticklabels=['C donor','D donor'],ylim=(70,102),xlim=(-.2,1.2),title=f'({letter}) {label} liver')
    ax.set_ylabel('Downstream acceptor use (%)')
g=ends[ends.radius_bp==0].sort_values('file')
ax=axs[2]
for i,r in enumerate(g.itertuples()):
    share=100*r.C2/(r.C+r.C2)
    ax.plot(share,i,'o',color='#087b75',ms=5)
    ax.text(share+1,i,f'{r.C2}/{r.C+r.C2}',va='center',fontsize=7)
ax.set(xlim=(48,106),ylim=(-.6,7.6),yticks=range(8),yticklabels=g.file.str[-6:],xlabel='C2 among C and C2 (%)',title='(c) Shared adrenal end')
ax.axvline(50,color='.6',ls=':',lw=.8)
for ax in axs:ax.spines[['top','right']].set_visible(False)
for ext in ('svg','pdf'):fig.savefig(root/('fetal_donor_acceptor_figure.'+ext))
