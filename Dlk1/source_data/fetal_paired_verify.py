"""Check all positive pairs using samtools SAM output and the STAR uniqueness tag."""
import hashlib,os,re,subprocess
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
ref=(root/'fetal_paired_mm10_terminal.txt').read_text().strip()
table=pd.read_table(root/'fetal_paired_fragments.tsv.gz')
for bam,group in table[table.end>=109460393].groupby('bam'):
    path=root/'fetal_paired_slices'/(bam+'.bam.gz')
    if os.name=='nt':cmd=['wsl','-d','Ubuntu','--','samtools','view','/mnt/'+path.drive[0].lower()+path.as_posix()[2:]]
    else:cmd=['samtools','view',str(path)]
    rows=group.set_index('fragment').to_dict('index')
    seen={k:[] for k in rows}
    proc=subprocess.Popen(cmd,stdout=subprocess.PIPE)
    for line in proc.stdout:
        name,rest=line.split(b'\t',1)
        key=hashlib.sha256(name).hexdigest()
        if key not in rows:continue
        f=rest.decode().strip().split('\t');flag=int(f[0])
        if flag&0xf0c:continue
        assert 'NH:i:1' in f[10:] and flag&3==3 and int(f[3])>=30
        pos=int(f[2])-1;cig=f[4];seq=f[8];qual=f[9]
        if 'N' in cig:
            j=109459892-pos
            n=109460111 if rows[key]['route']=='C' else 109460117
            word='CAGCACACCCAG'+ref[n-109460111:n-109460111+12]
            # Locate the exact junction using aligned positions even for upstream split reads.
            g=pos;q=0;ok=False
            for size,op in re.findall(r'(\d+)([MN])',cig):
                size=int(size)
                if op=='N' and (g,g+size)==(109459892,n):
                    ok=seq[q-12:q+12]==word and min(map(ord,qual[q-12:q+12]))>=53
                if op=='M':q+=size
                g+=size
            assert ok
            seen[key].append('junction')
        else:
            assert cig==str(len(seq))+'M' and pos+len(seq)==rows[key]['end']
            i=pos+len(seq)-109460111
            assert ref[i-12:i]==seq[-12:] and min(map(ord,qual[-12:]))>=53
            seen[key].append('mate')
    assert proc.wait()==0 and all(sorted(v)==['junction','mate'] for v in seen.values())
    print(bam,len(seen),'pairs verified')
