"""Score adrenal PacBio CCS reads at the two proximal end positions nominated in P7 brain."""
from pathlib import Path
import pandas as pd
from fetal_postnatal_linkage import inspect, ref, index, K, RIGHT
root=Path(__file__).resolve().parent
cache=root if (root/'ENCFF141ZHE_phase_molecules.tsv.gz').exists() else root.parent/'dlk1_adrenal_pacbio'
def main():
    rows=[]
    positions=[]
    for path in sorted(cache.glob('ENCFF*_phase_molecules.tsv.gz')):
        raw=pd.read_table(path)
        assert raw.read.is_unique
        for r in raw.itertuples():
            call=inspect(r.read_sequence.encode())
            if call and call['distal'] and call['outer_agrees'] and call['route'] in ['A','C','C2']:
                seq=r.read_sequence.encode()
                anchor=seq.index(ref(RIGHT,RIGHT+20))
                anchors=[]
                for i in range(anchor,len(seq)-K+1):
                    pos=index.get(seq[i:i+K])
                    if pos is not None and pos>=RIGHT:
                        anchors.append((i-anchor,pos-RIGHT))
                # Retain exact-word runs of at least four neighboring offsets.
                from itertools import groupby
                for _,run in groupby(enumerate(anchors),key=lambda a:(a[1][0]-a[0],a[1][1]-a[1][0])):
                    block=[pair for _,pair in run]
                    if len(block)>=4:
                        positions.append(dict(file=r.accession,read=r.read,route=call['route'],q_start=block[0][0],q_end=block[-1][0]+K,g_start=block[0][1],g_end=block[-1][1]+K))
            if call:
                rows.append(dict(file=r.accession,read=r.read,archived_route=r.route,cpg_allele=r.cpg_allele,distal_allele=r.distal_allele,**call))
    pd.DataFrame(positions).to_csv(root/'fetal_adrenal_distal_blocks.tsv',sep='\t',index=False)
    out=pd.DataFrame(rows)
    out.to_csv(root/'fetal_adrenal_raw_ends.tsv.gz',sep='\t',index=False)
    print(out.groupby(['file','route']).size().unstack(fill_value=0))
if __name__=='__main__':main()
