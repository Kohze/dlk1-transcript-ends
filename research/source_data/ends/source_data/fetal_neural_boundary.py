"""Evaluate postnatal neural boundaries as fetal C2 model ends with identical folds and background."""
from pathlib import Path
import pandas as pd
from fetal_fragment_scores import run as score
from fetal_c2_coexistence import run as junctions

root = Path(__file__).resolve().parent
ends = [109460381,109460446,109460499,109460622,109460638,109460700]
if __name__ == '__main__':
    junctions(ends, 'fetal_neural_boundary')
    score(root, ends, 'fetal_neural_boundary')
