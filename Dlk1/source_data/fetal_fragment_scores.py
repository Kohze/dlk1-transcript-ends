"""Score held-out Dlk1 alignments under the fitted uniform-start transcript mixtures."""
from pathlib import Path
import numpy as np
import pandas as pd
from fetal_end_models import compatible, fit

ROOT = Path(__file__).resolve().parent

def run(root, ends=(109460381, 109460446, 109460499, 109460622), prefix='fetal_fragment'):
    reference = pd.read_table(root / 'fetal_postnatal_M39_models.tsv')
    native = [(row.route, tuple(tuple(map(int, exon.split('-'))) for exon in row.exons.split(',')))
              for row in reference.itertuples()]
    long_index, = [idx for idx, (route, _) in enumerate(native) if route == 'C2']
    long_exons = native[long_index][1]
    manifest = pd.read_table(root / 'fetal_c2_coexistence_end_model_test.tsv')
    scores = []
    components = []
    for bam in manifest.bam.unique():
        reads = pd.read_table(root / f'{bam}_fragments.tsv.gz')
        reads['fold'] = [int(value[:8], 16) % 5 for value in reads.fragment]
        counts = reads.groupby(['blocks', 'fold']).size().unstack(fill_value=0)
        blocks = [tuple(tuple(map(int, exon.split('-'))) for exon in v.split(',')) for v in counts.index]
        donor, acceptor = long_exons[-2][1], long_exons[-1][0]
        categories = []
        for chain in blocks:
            junctions = [(left[1], right[0]) for left, right in zip(chain, chain[1:])]
            if (donor, acceptor) in junctions:
                category = 'C2 junction'
            elif len(chain) == 1 and chain[0][0] >= acceptor:
                end = chain[0][1]
                category = 'Terminal through 381' if end <= 109460381 else (
                    'Terminal 382-622' if end <= 109460622 else 'Terminal beyond 622')
            elif junctions:
                category = 'Other junctions'
            else:
                category = 'Other contiguous'
            categories.append(category)
        categories = np.array(categories)
        background_catalog = [chain for _, chain in native] + [
            long_exons[:-1] + ((long_exons[-1][0], end),)
            for end in (109460381, 109460446, 109460499, 109460622)]
        background_lengths = np.array([sum(b-a for a,b in chain)-99 for chain in background_catalog])
        background_mask = np.array([[compatible(b, chain) for chain in background_catalog] for b in blocks])
        background = (background_mask / background_lengths).mean(axis=1)
        common = None
        for end in ends:
            proximal = ('C2', long_exons[:-1] + ((long_exons[-1][0], end),))
            for mode in ('added', 'replaced'):
                catalog = [entry for idx, entry in enumerate(native) if idx != long_index or mode == 'added'] + [proximal]
                lengths = np.array([sum(b-a for a,b in chain)-99 for _, chain in catalog])
                mask = np.array([[compatible(b, chain) for _,chain in catalog] for b in blocks])
                supported = mask.any(axis=1)
                if common is None:
                    common = supported
                assert np.array_equal(common, supported), 'Catalogs must score the same held-out reads'
                patterns, idx = np.unique(mask, axis=0, return_inverse=True)
                for fold in range(5):
                    train = np.bincount(idx, weights=counts.sum(axis=1)-counts[fold], minlength=len(patterns))
                    abundance = fit(patterns, train, lengths)
                    abundance /= abundance @ lengths
                    test = counts[fold].to_numpy()
                    use = supported & (test > 0)
                    probabilities = mask[use] @ abundance
                    assert np.all(probabilities > 0)
                    if mode == 'replaced' and end in (109460381, 109460622):
                        score = np.log(0.99 * probabilities + 0.01 * background[use])
                        for category in np.unique(categories[use]):
                            keep = categories[use] == category
                            components.append(dict(bam=bam, fold=fold, end=end, category=category,
                                                   reads=test[use][keep].sum(),
                                                   log_score=test[use][keep] @ score[keep]))
                    scores.append(dict(bam=bam, end=end, mode=mode, fold=fold,
                                       scored=test[use].sum(), unsupported=test[~supported].sum(),
                                       log_score=test[use] @ np.log(probabilities),
                                       **{f'log_score_background_{permille}': test[use] @ np.log(
                                           (1-permille/1000)*probabilities + permille/1000*background[use])
                                          for permille in (1, 10, 50)},
                                       long_C2_fragment_weight=abundance[long_index]*lengths[long_index] if mode=='added' else 0.))
    pd.DataFrame(components).to_csv(root/f'{prefix}_score_components.tsv', sep='\t', index=False)
    pd.DataFrame(scores).to_csv(root/f'{prefix}_scores.tsv', sep='\t', index=False)
if __name__ == '__main__':
    run(ROOT)
