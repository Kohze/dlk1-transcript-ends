"""Classify contiguous terminal read starts by compatibility with the two proximal ends."""
import numpy as np
from fetal_postnatal_M39 import native
from fetal_position_test import START, END, READ, score_positions

if __name__ == '__main__':
    catalogue = native()
    c2, = [chain for route, chain in catalogue if route == 'C2']
    boundaries = [109460381, 109460622]
    models = {'M39': catalogue}
    for boundary in boundaries:
        chain = (*c2[:-1], (c2[-1][0], boundary))
        models[str(boundary)] = catalogue + [('C2', chain)]
    # For half-open alignments, a read ending exactly at the boundary still fits.
    edges = np.array([START, *(b - READ + 1 for b in boundaries), END - READ + 1])
    score_positions(models, 'M39', 'fetal_boundary_classes', edges)
