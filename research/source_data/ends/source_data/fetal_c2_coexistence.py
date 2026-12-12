"""Refit the same fetal reads with short-only versus coexisting long and short C2 ends."""
from pathlib import Path
import pandas as pd
from fetal_end_models import main as compare
ROOT=Path(__file__).resolve().parent
def run(ends=(109460381,109460446,109460499,109460622), prefix='fetal_c2_coexistence'):
    table=pd.read_table(ROOT/'fetal_postnatal_M39_models.tsv')
    native=[(r.route,tuple(tuple(map(int,p.split('-'))) for p in r.exons.split(','))) for r in table.itertuples()]
    ex,=[chain for route,chain in native if route=='C2']
    variants={}
    for end in ends:
        extra=('C2',ex[:-1]+((ex[-1][0],end),))
        for mode in ['added','replaced']:
            base=native if mode=='added' else [(r,c) for r,c in native if r!='C2']
            variants[f'{mode}_{end}']=base+[extra]
    compare(variants,prefix)
if __name__=='__main__':run()
