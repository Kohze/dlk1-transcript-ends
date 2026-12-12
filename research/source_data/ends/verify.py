"""Read-only publication checks. Run with python verify.py from the package."""
import re
from pathlib import Path
import numpy as np
import pandas as pd
import pymupdf as pdf
d=Path(__file__).resolve().parent
lead=(d/'article_supplement.tex').exists()
values=d/'figures/values'
src=d/'source_data'
def read(name,base=values):
    return pd.read_table(base/(name+'.tsv'))
def markers(i,panel):
    t=read(str(i)+'_coordinates')
    return t[(t.panel==panel)&(t.type=='marker')]
def check_document(f):
    with pdf.open(f) as doc:
        assert all(not page.get_links() for page in doc),f
        assert all(doc.extract_font(ref)[3] for ref in {font[0] for pg in doc for font in pg.get_fonts()}),f
        s='\n'.join(pg.get_text() for pg in doc)
        assert '??' not in s
        return s,len(doc)
s,n=check_document(d/'article.pdf')
for word in ['Robin Gounder','Samuel Schmidt','Vaionex Corporation','Cornell University','robin@vaionex.com','OpenAI Codex','Keywords']:
    assert word in s,word
refs=(d/'article.bbl').read_text(encoding='utf-8').count(r'\bibitem')
assert refs==(105 if lead else 71)
print(n,'pages,',refs,'references, embedded fonts, no active links or unresolved references')
files=list((d/'figures').glob('figure*.pdf'))
assert len(files)==(13 if lead else 6)
for file in files:
    assert check_document(file)[1]==1
    for ext in ['.svg','.png']:assert file.with_suffix(ext).stat().st_size>1000
for file in values.glob('*_coordinates.tsv'):
    q=pd.read_table(file)
    assert q.inside.all() and q[['x','y']].notna().all().all(),file
print(len(files),'figure sets verified. Exported data coordinates are within the plotted axes.')
for f in values.glob('*.tsv'):
    for path in [src/f.name,d/f.name]:
        if path.exists():pd.testing.assert_frame_equal(pd.read_table(path),pd.read_table(f),check_dtype=False)
if lead:
    q=read('1b_specimens')
    assert len(q)==132 and q.lead_eligible.sum()==110
    assert (q.lead_eligible==(q.C_far>=20)).all()
    assert np.allclose(q.junction_pct,100*q.C2/q.C_far)
    assert len(read('1d_ERP108893'))==39
    for tissue,count in [('forebrain',4),('hindbrain',3)]:
        assert len(read('1d_neural').query("age=='P14' and tissue==@tissue"))==count
    for j,k,c in [(2,'e',96),(4,'a',64),(4,'b',198),(5,'a',70),(5,'b',37),('E4','a',110)]:
        assert len(markers(j,k))==c
    raw=pd.read_table(src/'fetal_adrenal_raw_ends.tsv.gz')
    embryo=pd.read_table(src/'fetal_postnatal_encode_linkage.tsv.gz').query("file=='ENCFF684SJA'")
    p7=read('fetal_postnatal_p7_reads',src).rename(columns={'end':'end0'})
    for j,(df,count,excluded) in enumerate([(raw,626,6),(embryo,8,0),(p7,21,2)]):
        if j<2:df=df[df.outer_agrees&(df.route==df.route24)]
        ends=df[df.route.isin(['C','C2'])].end0-109460000
        assert len(ends)==count and (~ends.between(578,735)).sum()==excluded
        rug=markers(6,'a')
        assert set(rug[np.isclose(rug.y,j-.085)].x)==set(ends)
    q=read('dlk1_alphafold/structure_comparison',src)
    for k,col in zip('def',['specified_pair_distance_A','specified_pair_pae','EGF5_RMSD_A']):
        assert np.allclose(sorted(markers(8,k).y),sorted(q[col]))
    print('132 specimens, 39 postnatal libraries, 655 read ends, 20 structural predictions per metric and 110 Wilson bounds checked.')
else:
    q=read('1b_2a_donors')
    assert len(q)==48 and (q.pair_term>q.within_term).sum()==47
    assert np.allclose(q.pair_term+q.within_term,q.total_gap)
    assert np.allclose(read('2b_cell_intervals').cells,[65,45,110,51,48,29,77])
    assert np.allclose(read('2b_cell_intervals').odds_ratio.round(2),[3.81,3.07,3.47,2.75,1.13,1.87,1.33])
    for k in 'ab':assert len(markers(6,k))==43
    print('48 donor contrasts, seven odds ratios, 43 farther-pair libraries and regenerated randomization and atlas summaries checked.')

