"""Score paired junction and terminal-position predictions for two M39 C2 end models."""
from fetal_postnatal_M39 import native
from fetal_position_test import score_positions

if __name__ == '__main__':
    catalogue = native()
    c2, = [chain for route, chain in catalogue if route == 'C2']
    chosen = {'M39': catalogue}
    for boundary in [109460381, 109460622]:
        chain = (*c2[:-1], (c2[-1][0], boundary))
        chosen[str(boundary)] = catalogue + [('C2', chain)]
    score_positions(chosen, 'M39', 'fetal_M39_position')
