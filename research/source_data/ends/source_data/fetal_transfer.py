"""Transfer one fitted C2 fraction to untouched libraries under fixed transcript catalogues."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_end_models import HERE, A, models, compatible, fit


def run():
    libraries = pd.read_table(HERE / 'fetal_end_model_test.tsv').query("model == 'M21'").set_index('bam')
    columns = {}
    for bam in libraries.index:
        fragments = pd.read_table(HERE / (bam + '_fragments.tsv.gz'))
        assert fragments.fragment.is_unique
        columns[bam] = fragments.blocks.value_counts()
    counts = pd.DataFrame(columns).fillna(0)
    blocks = [tuple(tuple(map(int, x.split('-'))) for x in pattern.split(',')) for pattern in counts.index]
    variants = models()
    # Form compatibility classes once, then refit on the permitted libraries only.
    inputs = {}
    for key in ['M21', 'short_C2', 'free_both', 'RefSeq_added']:
        tx = variants[key]
        compatibility = np.array([[compatible(b, ex) for _, ex in tx] for b in blocks])
        mask, inverse = np.unique(compatibility, axis=0, return_inverse=True)
        classes = pd.DataFrame(counts.values, columns=counts.columns).groupby(inverse).sum()
        # Equalize contributions after restricting to model-compatible fragments.
        classes = classes.div(classes[mask.any(axis=1)].sum())
        eff = np.array([sum(b-a for a,b in ex)-99 for _,ex in tx])
        routes = np.array([name for name,_ in tx])
        inputs[key] = (classes, mask, eff, routes)

    def estimate(train):
        ans = {'direct_mean': libraries.loc[train, 'observed'].mean()/100}
        for key,(cls,mask,eff,routes) in inputs.items():
            w = fit(mask, cls[train].sum(axis=1).to_numpy(), eff)
            ans[key] = w[routes=='C2'].sum()/w[np.isin(routes,['C2','C'])].sum()
        return ans

    out = []
    def record(target, tissue, protocol, c2, n, estimates):
        for model, p in estimates.items():
            assert 0 < p < 1 and n > 0
            out.append(dict(target=target,tissue=tissue,protocol=protocol,model=model,C2=c2,depth=n,
                            forecast_pct=100*p,observed_pct=100*c2/n,error_pp=100*abs(p-c2/n),
                            log_loss=-(c2*np.log(p)+(n-c2)*np.log1p(-p))/n))
    for key, g in libraries.groupby('tissue'):
        train = libraries.index[libraries.tissue!=key].tolist()
        estimates = estimate(train)
        for bam,row in g.iterrows():
            c2=round(row.observed*row.informative/100)
            record(bam,key,'opposite_tissue',c2,row.informative,estimates)
    estimates=estimate(libraries.index.tolist())
    ext=pd.read_table(A/'dlk1_independent_forms.tsv').query('C_pair_depth >= 20')
    assert ext.unit.is_unique and len(ext)==96
    for row in ext.itertuples():
        record(row.external_id,row.tissue,'external_series',row.C2,row.C_pair_depth,estimates)
    z=pd.DataFrame(out)
    z.to_csv(HERE/'fetal_transfer_specimens.tsv',sep='\t',index=False)
    means=z.groupby(['protocol','model'])[['error_pp','log_loss']].mean()
    balanced=z.groupby(['protocol','model','tissue'])[['error_pp','log_loss']].mean().groupby(['protocol','model']).mean()
    summary=means.join(balanced,rsuffix='_tissue_balanced')
    summary.to_csv(HERE/'fetal_transfer_summary.tsv',sep='\t')
    print(summary.to_string())
if __name__=='__main__':run()
