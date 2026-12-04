"""Search other available cDNAs for a comparable gap without requiring the same exact breakpoint."""
from itertools import product
from pathlib import Path
import pandas as pd
from fetal_postnatal_linkage import ref,rc,RIGHT
from fetal_adrenal_distal_routes import cache
root=Path(__file__).resolve().parent
def run():
    blocks=pd.read_table(root/'fetal_adrenal_distal_blocks.tsv')
    brain=pd.read_table(root/'fetal_postnatal_encode_reads.tsv.gz')[['file','read','sequence']].assign(source='neural')
    adrenal=pd.concat([pd.read_table(p,usecols=['accession','read','read_sequence']).rename(columns={'accession':'file','read_sequence':'sequence'}) for p in sorted(cache.glob('ENCFF*_phase_molecules.tsv.gz'))]).assign(source='adrenal')
    reads=pd.concat([brain,adrenal])
    assert not reads.duplicated(['file','read']).any()
    panel=[]
    for (file,read,route),g in blocks.groupby(['file','read','route']):
        g=g.sort_values('q_start').reset_index(drop=True)
        jumps=(g.g_start-g.q_start).diff()
        if jumps.max()<1000:continue
        i=jumps.idxmax()
        left,right=RIGHT+g.loc[i-1,'g_end'],RIGHT+g.loc[i,'g_start']
        for k in [12,16,20]:
            # Numerous offsets on each side permit local substitutions and small indels.
            reference=ref(109452800,109463800)
            flanks=[]
            for a,b in [(left-85,left-10),(right+10,right+85)]:
                flanks.append([(p,ref(p,p+k)) for p in range(a,b-k+1,4) if reference.count(ref(p,p+k))==1])
            for r in reads.itertuples():
                seq=r.sequence.encode()
                hits=[]
                for oriented in [seq,rc(seq)]:
                    positions=[[(p,oriented.index(w)) for p,w in flank if oriented.count(w)==1] for flank in flanks]
                    offsets=[(b-a)-(j-i) for (a,i),(b,j) in product(*positions) if j>i]
                    if offsets:hits.extend(offsets)
                if hits:
                    median=float(pd.Series(hits).median())
                    panel.append(dict(source=r.source,file=r.file,read=r.read,target=route,probe=k,pairs=len(hits),missing=median,
                        matches_gap=abs(median-(right-left))<=40,continuous=abs(median)<=40))
    out=pd.DataFrame(panel)
    out.to_csv(root/'fetal_adrenal_gap_recurrence.tsv',sep='\t',index=False)
    print(reads.groupby('source').size())
    print(out.groupby(['target','probe','source']).agg(spanning=('read','size'),gapped=('matches_gap','sum'),continuous=('continuous','sum')))
if __name__=='__main__':run()
