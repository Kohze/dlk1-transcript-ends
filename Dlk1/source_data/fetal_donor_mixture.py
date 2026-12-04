"""Separate changes in the Dlk1 acceptor share from changes in donor composition."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
def source(name):
    for base in (root,root.parent,root.parents[2]/'output/manuscripts/Dlk1/source_data'):
        if (base/name).is_file(): return base/name
    raise FileNotFoundError(name)

libraries=[]
for cohort,file in [('sorted','fetal_sorted_liver_population.tsv'),('Cardoso-Moreira','dlk1_independent_forms.tsv'),('ENCODE','dlk1_encode_forms.tsv')]:
    raw=pd.read_table(source(file))
    if 'tissue' in raw:raw=raw.loc[raw.tissue=='liver']
    raw=raw.assign(day=pd.to_numeric(raw.age.astype(str).str.removeprefix('E'), errors='coerce')).dropna(subset=['day'])
    raw['sample']=raw[{'sorted':'geo_accession','Cardoso-Moreira':'unit','ENCODE':'biosample'}[cohort]]
    raw['cohort']=cohort
    libraries.append(raw[['cohort','sample','day','C','C2','D','D2']])
data=pd.concat(libraries,ignore_index=True)
assert data['sample'].is_unique
specimens=[]
intervals=[]
for depth in (10,20):
    usable=data[(data.C+data.C2>=depth)&(data.D+data.D2>=depth)].copy()
    total=usable[['C','C2','D','D2']].sum(axis=1)
    usable['weight_D']=(usable.D+usable.D2)/total
    usable['acceptor_C']=100*usable.C2/(usable.C+usable.C2)
    usable['acceptor_D']=100*usable.D2/(usable.D+usable.D2)
    usable['acceptor_all']=100*(usable.C2+usable.D2)/total
    usable['association_term']=usable.weight_D*(usable.acceptor_D-usable.acceptor_C)
    np.testing.assert_allclose(usable.acceptor_C+usable.association_term,usable.acceptor_all)
    specimens.append(usable.assign(minimum=depth))
    for cohort,group in usable.groupby('cohort'):
        stages=group.groupby('day').agg(n=('sample','size'),weight=('weight_D','mean'),total=('acceptor_all','mean'))
        # Within each stage, donor-specific means share the equal-specimen weighting of the total.
        for day,g in group.groupby('day'):
            stages.loc[day,'c']=np.average(g.acceptor_C,weights=1-g.weight_D)
            stages.loc[day,'d']=np.average(g.acceptor_D,weights=g.weight_D)
        for day,b in stages.iterrows():
            if day-1 not in stages.index:continue
            a=stages.loc[day-1]
            w=(a.weight+b.weight)/2
            c=(1-w)*(b.c-a.c)
            d=w*(b.d-a.d)
            mix=(b.weight-a.weight)*((b.d+a.d)-(b.c+a.c))/2
            assert np.isclose(c+d+mix,b.total-a.total)
            intervals.append([cohort,depth,day-1,day,int(a.n),int(b.n),b.total-a.total,c,d,mix])
spec=pd.concat(specimens,ignore_index=True)
spec.to_csv(root/'fetal_donor_mixture_specimens.tsv',sep='\t',index=False)
steps=pd.DataFrame(intervals,columns='cohort minimum early late n_early n_late total_change within_C within_D donor_mix'.split())
steps.to_csv(root/'fetal_donor_mixture_intervals.tsv',sep='\t',index=False)
print(spec[spec.minimum==20].groupby('cohort')[['weight_D','association_term']].agg(['size','median','min','max']).round(3))
print(steps[steps.minimum==20].round(3).to_string(index=False))
