"""Rebuild nuclear tables in a fresh directory from public raw reads or a local archive."""
from init import *
import tempfile,requests,subprocess,shutil
local=Path(sys.argv[1]) if len(sys.argv)>1 else None
with tempfile.TemporaryDirectory() as td:
 tmp=Path(td)
 for f in [*o.glob('*.py'),o/'nuclear_manifest.tsv',o/'fetal_clone_reference.fa',o/'nuclear_markers.tsv']:shutil.copy(f,tmp)
 raw=tmp/'cache';raw.mkdir()
 for f in ac.glob('ENCSR*.json'):shutil.copy(f,raw)
 for m in pd.read_table(o/'nuclear_manifest.tsv').itertuples():
  dest=raw/(m.acc+'.fastq.gz')
  if local:shutil.copy(local/dest.name,dest)
  else:
   with requests.get(m.url,stream=True,timeout=120)as response:
    response.raise_for_status()
    with dest.open('wb')as h:
     for block in response.iter_content(2**19):h.write(block)
  assert hashlib.md5(dest.read_bytes()).hexdigest()==m.md5
 for m in pd.read_table(o/'nuclear_alignment.tsv').bam.unique():
  if local:shutil.copy(local/(m+'.bam'),raw)
 for prog in ['extract_reads','exact','marker','bam','joint','stress']:
  print('Running',prog,flush=True)
  out=subprocess.run([sys.executable,'-B',prog+'.py'],cwd=tmp,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
  if out.returncode:print(out.stdout.decode(errors='replace')[-950:]);raise RuntimeError(prog)
 for f in ['nuclei_exact','marker_hits','joint','nuclear_alignment','samples','context_test']:
  def ordered(p):
   t=pd.read_table(p/(f+'.tsv'))
   return t.sort_values(list(t.columns)).reset_index(drop=True)
  pd.testing.assert_frame_equal(ordered(o),ordered(tmp),check_exact=True)
  print('Matched',f,flush=True)

