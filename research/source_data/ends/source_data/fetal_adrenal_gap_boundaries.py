"""Score possible boundaries of each large internal gap against the complete intervening read sequence."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_postnatal_linkage import RIGHT,ref
from fetal_adrenal_distal_routes import cache,edit_distance

root=Path(__file__).resolve().parent
def distances(query,target):
    # All global prefix-versus-prefix distances.
    out=np.zeros((len(query)+1,len(target)+1),dtype=int)
    out[0]=np.arange(len(target)+1);out[:,0]=np.arange(len(query)+1)
    for i,x in enumerate(query,1):
        for j,y in enumerate(target,1):
            out[i,j]=min(out[i-1,j]+1,out[i,j-1]+1,out[i-1,j-1]+(x!=y))
    return out
def main():
    blocks=pd.read_table(root/'fetal_adrenal_distal_blocks.tsv')
    catalog=pd.read_table(root/'fetal_adrenal_regional_junctions.tsv')
    variants=pd.read_table(root/'fetal_postnatal_cast_variants.tsv')
    records=[]
    for (file,read,route),g in blocks.groupby(['file','read','route']):
        g=g.sort_values('q_start').reset_index(drop=True)
        jumps=(g.g_start-g.q_start).diff()
        if jumps.max()<1000:continue
        right=g.iloc[jumps.idxmax()];left=g.iloc[jumps.idxmax()-1]
        seq=pd.read_table(cache/(file+'_phase_molecules.tsv.gz')).set_index('read').at[read,'read_sequence'].encode()
        anchor=seq.index(ref(RIGHT,RIGHT+20))
        # Include 30 bases of the flanking supported blocks on both sides.
        start,end=RIGHT+left.g_end-30,RIGHT+right.g_start+30
        query=seq[anchor+left.q_end-30:anchor+right.q_start+30]
        # Include placements up to 20 bases beyond either flanking block.
        for hap in ['B6','CAST']:
            def genome(a,b):
                bases=bytearray(ref(a,b))
                if hap=='CAST':
                    for v in regional.itertuples():
                        if a<=v.pos0<b:
                            assert len(v.B6)==len(v.CAST)==1 and bases[v.pos0-a]==ord(v.B6)
                            bases[v.pos0-a]=ord(v.CAST)
                return bytes(bases)
            regional=variants[(variants.pos0.between(start-2,RIGHT+left.g_end+23)|variants.pos0.between(RIGHT+right.g_start-23,end+2))&(variants['filter']=='PASS')]
            first=genome(start,RIGHT+left.g_end+21);last=genome(RIGHT+right.g_start-21,end)
            prefix=distances(query,first);suffix=distances(query[::-1],last[::-1])[::-1]
            for a in range(10,len(first)+1):
                for b in range(10,len(last)+1):
                    donor,acceptor=start+a,end-b
                    score=int((prefix[:,a]+suffix[:,b]).min())
                    motif=(genome(donor,donor+2)+genome(acceptor-2,acceptor)).decode()
                    records.append(dict(haplotype=hap,file=file,read=read,route=route,donor0=donor,acceptor0=acceptor,edits=score,motif=motif))
            local=[r for r in records if r['file']==file and r['haplotype']==hap]
            best=min(r['edits'] for r in local)
            example=next(r for r in local if r['edits']==best)
            assert edit_distance(query,genome(start,example['donor0'])+genome(example['acceptor0'],end))==best
    scores=pd.DataFrame(records)
    cat=catalog.assign(donor0=catalog.start-1,acceptor0=catalog.end)
    scores=scores.merge(cat[['donor0','acceptor0','strand','samples_count','coverage_sum','snaptron_id']],how='left',on=['donor0','acceptor0'])
    scores.to_csv(root/'fetal_adrenal_gap_boundaries.tsv.gz',sep='\t',index=False)
    for r,g in scores.groupby(['route','haplotype']):
        h=g[g.edits==g.edits.min()]
        print(r,'minimum',h.edits.min(),len(h),'motifs',h.motif.value_counts().to_dict())
        print('best catalogue',g.dropna(subset=['snaptron_id']).nsmallest(4,'edits')[['donor0','acceptor0','edits','motif','strand','samples_count','coverage_sum']].to_string(index=False))
        print('canonical',g[g.motif.isin(['GTAG','GCAG','ATAC'])].edits.min())
if __name__=='__main__':main()
