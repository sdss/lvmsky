"""Clean / contaminated / excluded Sky fibers and the block coverage gate for several clean criteria.

Reads ``outputs/sky_fibers_*.csv`` written by ``skyfiber_stats.py``. For every exposure, spectrograph and
clean criterion (3 sigma_G, ratio <= 1/100, 1/50, 1/30, 1/10), with exclusion at ratio > 1/2:
counts per telescope and the gate for clean-only and clean + contaminated. The edge rule is evaluated
as now (``fit_supported_block``: a selected fiber at the spectrograph's first and last fiberid) and
relaxed (a selected fiber among the 2 or 3 outermost Sky fibers at each end).
"""

import sys
from pathlib import Path

import numpy as np
from astropy.table import Table, vstack

from skysub.sky_subtraction_block.lsf import slit_basis

OUT = Path(__file__).resolve().parent / 'outputs'
EXCLUDE = 0.5
CRITERIA = {'3sigma': None, '1/100': 0.01, '1/50': 0.02, '1/30': 1 / 30, '1/10': 0.1}
EDGES = (1, 2, 3)  # 1 = current rule


def gate(positions, lower, upper, sky, edge):
    positions = np.unique(positions)
    if len(positions) < 8:
        return 'few'
    basis, _ = slit_basis(positions, lower, upper, 4)
    if np.linalg.matrix_rank(basis) < 4 or np.linalg.cond(basis) > 1e3:
        return 'basis'
    lo, hi = (lower, upper) if edge == 1 else (sky[edge - 1], sky[-edge])
    if positions.min() > lo or positions.max() < hi:
        return 'edge'
    if np.diff(positions).max() > 2 * np.diff(sky).max():
        return 'gap'
    return 'ok'


def main(tags):
    fibers = vstack([Table.read(OUT / f'sky_fibers_{t}.csv') for t in tags])
    rows = []
    for exposure in np.unique(fibers['exposure']):
        f = fibers[fibers['exposure'] == exposure]
        for sp in np.unique(f['spectrograph']):
            s = f[f['spectrograph'] == sp]
            fid = np.asarray(s['fiberid'], float)
            sky = np.sort(fid)
            lower, upper = (sp - 1) * 648 + 1.0, sp * 648.0
            usable = np.asarray(s['category']) != 'unusable'
            ratio = np.nan_to_num(np.asarray(s['ratio'], float))
            detected = (np.asarray(s['n_gaia_sources']) > 0) & (np.asarray(s['gaia_over_sigma_g'], float) >= 3)
            excluded = usable & (ratio > EXCLUDE)
            for name, cut in CRITERIA.items():
                clean = usable & ~excluded & (~detected if cut is None else ratio <= cut)
                cont = usable & ~excluded & ~clean
                row = dict(exposure=exposure, spectrograph=int(sp), criterion=name)
                for t in ('SkyE', 'SkyW'):
                    m = np.asarray(s['telescope']) == t
                    row[f'{t}_clean'], row[f'{t}_cont'], row[f'{t}_excl'] = (int(np.sum(m & x)) for x in (clean, cont, excluded))
                for edge in EDGES:
                    row[f'clean_edge{edge}'] = gate(fid[clean], lower, upper, sky, edge)
                    row[f'all_edge{edge}'] = gate(fid[clean | cont], lower, upper, sky, edge)
                rows.append(row)
    table = Table(rows=rows)
    table.write(OUT / 'thresholds.csv', overwrite=True)
    return table


if __name__ == '__main__':
    main(sys.argv[1:] or ['local', 'mastdr3_more'])
