"""Recompute the integrative analysis for this paper in a temporary directory."""
from pathlib import Path
import tempfile,sys,shutil,subprocess
import pandas as pd
import pymupdf as pdf
p=Path(__file__).resolve().parent
def run(path,script):
 subprocess.run([sys.executable,'-X','utf8','-B',script+'.py'],cwd=path,check=True)
with tempfile.TemporaryDirectory() as work:
 q=Path(work)
 shutil.copytree(p/'analysis',q/'analysis')
 calc=q/'analysis'/'dlk1_resolution'
 for name in ['adrenal', 'per_sample', 'linkage']:run(calc,name)
 targets=p/'source_data'/'additional'
 for name in ['adrenal_per_sample', 'adrenal_bounds', 'brain_linkage', 'brain_pairs']:
  left=targets/(name+'.tsv')
  pd.testing.assert_frame_equal(pd.read_table(left),pd.read_table(calc/left.name),check_dtype=False,rtol=1e-8,atol=1e-10)
  print('Verified',left.name)
 if (p/'source_data/nuclear').exists():
  n=q/'nuclear'
  shutil.copytree(p/'source_data/nuclear',n)
  for name in ['exact','joint','stress']:run(n,name)
  for name in ['nuclei_exact','joint','marker_hits','samples','context_test']:
   f=name+'.tsv'
   pd.testing.assert_frame_equal(pd.read_table(n/f),pd.read_table(p/'source_data/nuclear'/f))
  for f in ['joint.tsv','marker_hits.tsv','nuclear_markers.tsv']:shutil.copyfile(n/f,q/'analysis'/f)
 run(q/'analysis','art')
 f='nuclei'+'.pdf'
 with pdf.open(p/'figures'/f) as ref,pdf.open(q/'analysis/figures'/f)as gen:
  assert ref[0].get_text().split()==gen[0].get_text().split()
  print(f,'labels match. Identical pixels at 144 dpi:',ref[0].get_pixmap(dpi=144).samples==gen[0].get_pixmap(dpi=144).samples)

