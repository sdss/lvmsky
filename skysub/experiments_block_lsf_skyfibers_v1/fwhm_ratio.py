"""FWHM of the block LSF (product LSF extension) against the median LSF of the same telescope type.

For every fiber row of a block SkyML product: ratio = FWHM_block / FWHM_median, where FWHM_median is the
FWHM of the Science (for Science rows) or own-telescope (SkyE/SkyW rows) median decomposition LSF
(MED_LSF_*), both from ``rendering.fwhm_grid``-type profile diagnostics, on the R and Z channels.
"""

import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table

from skysub.sky_subtraction.reconstruction import lsf_surface_state_from_cubes
from skysub.sky_subtraction.rendering import fwhm_grid

OUT = Path(__file__).resolve().parent / 'outputs'
CHANNELS = {'R': (5800.0, 7500.0), 'Z': (7600.0, 9700.0)}


def ratios(path):
    with fits.open(path) as h:
        wave = np.asarray(h['WAVE'].data, float)
        block = np.asarray(h['LSF'].data, float)
        slit = Table(h['SLITMAP'].data)
        labels = [str(x[0]).strip() for x in h['MED_LABELS'].data]
        cubes = tuple(h['MED_' + n].data for n in ('LSF_COEF', 'LSF_KNOTS', 'LSF_META'))
        meta = Table(h['BLOCK_LSF_META'].data)
        expnum = int(h[0].header['EXPOSURE'])
    median = {label: fwhm_grid(lsf_surface_state_from_cubes(cubes, i), wave) for i, label in enumerate(labels)}
    tel = np.char.strip(np.asarray(slit['telescope']).astype(str))
    rows = []
    for i in np.flatnonzero(np.isin(tel, labels) & (np.asarray(slit['fibstatus']) == 0)):
        sp = int(slit['spectrographid'][i])
        for ch, (lo, hi) in CHANNELS.items():
            take = (wave >= lo) & (wave <= hi) & np.isfinite(block[i]) & (block[i] > 0)
            r = block[i, take] / median[tel[i]][take]
            adopted = bool(meta['adopted'][(meta['spectrograph'] == sp) & (meta['channel'] == ch)][0])
            rows.append(dict(expnum=expnum, fiberid=int(slit['fiberid'][i]), spectrograph=sp, telescope=tel[i],
                             channel=ch, block_adopted=adopted, ratio_median=np.median(r),
                             ratio_min=r.min(), ratio_max=r.max(), max_abs_dev=np.abs(r - 1).max()))
    return Table(rows=rows)


if __name__ == '__main__':
    from astropy.table import vstack
    t = vstack([ratios(p) for p in sys.argv[1:]])
    t.write(OUT / 'fwhm_ratio.csv', overwrite=True)
    for key in sorted(set(zip(t['expnum'], t['channel'], t['telescope']))):
        g = t[(t['expnum'] == key[0]) & (t['channel'] == key[1]) & (t['telescope'] == key[2])]
        print(*key, 'n', len(g), 'adopted', bool(g['block_adopted'].all()),
              'median ratio %.3f [p5 %.3f p95 %.3f]' % (np.median(g['ratio_median']), *np.percentile(g['ratio_median'], [5, 95])),
              'max|dev| p95 %.3f max %.3f' % (np.percentile(g['max_abs_dev'], 95), g['max_abs_dev'].max()))
