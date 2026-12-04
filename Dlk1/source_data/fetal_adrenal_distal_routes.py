"""Compare complete splice-segment sequence of distal-reaching CCS reads with every canonical route."""
from pathlib import Path
import pandas as pd
from fetal_postnatal_linkage import LEFT, RIGHT, J, ref

root=Path(__file__).resolve().parent
cache=root if (root/'ENCFF141ZHE_phase_molecules.tsv.gz').exists() else root.parent/'dlk1_adrenal_pacbio'
def edit_distance(a,b):
    previous=list(range(len(b)+1))
    for i,x in enumerate(a,1):
        row=[i]
        for j,y in enumerate(b,1):
            row.append(min(row[-1]+1,previous[j]+1,previous[j-1]+(x!=y)))
        previous=row
    return previous[-1]
def main():
    calls=pd.read_table(root/'fetal_adrenal_raw_ends.tsv.gz')
    selected=calls[calls.distal & calls.outer_agrees & calls.route.isin(['A','C','C2'])]
    templates={'A':ref(LEFT,RIGHT),**{route:ref(LEFT,a)+ref(b,RIGHT) for route,(a,b) in J.items()}}
    rows=[]
    for r in selected.itertuples():
        reads=pd.read_table(cache/(r.file+'_phase_molecules.tsv.gz')).set_index('read')
        seq=reads.at[r.read,'read_sequence'].encode()
        left,right=[seq.index(ref(x,x+20)) for x in [LEFT,RIGHT]]
        observed=seq[left:right]
        for route,model in templates.items():
            rows.append(dict(file=r.file,read=r.read,assigned=r.route,model=route,segment_bp=right-left,
                             template_bp=len(model),edit_distance=edit_distance(observed,model)))
    out=pd.DataFrame(rows)
    out.to_csv(root/'fetal_adrenal_distal_route_distances.tsv',sep='\t',index=False)
    print(out.pivot(index=['file','assigned'],columns='model',values='edit_distance'))
if __name__=='__main__':main()
