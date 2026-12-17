"""Sky-fiber categories under the proposed Gaia criteria and the block-LSF coverage gate.

For every exposure and spectrograph: SkyE/SkyW fibers split into
  unusable      not eligible (fibstatus != 0, incomplete Gaia match, bad synthetic G),
  excluded      Gaia ratio > 1/5,
  contaminated  ratio <= 1/5 and Gaia G flux >= 3 sigma_G,
  clean         no Gaia source, or Gaia G flux < 3 sigma_G,
and the coverage gate of ``sky_subtraction_block.lsf.fit_supported_block`` is evaluated for
  (a) the current selection (``select_fibers``, ratio <= 1/100 with its lowest-ratio fallback),
  (b) clean only, (c) clean + contaminated.

sigma_G is ``lvm_flux_plus_sky_g_err``: the error of the Gaia-G-passband weighted mean flux density of the
fiber, from CFrame IVAR over all MASK == 0 pixels of the native grid (``decomp_adapter.synthetic_g``, the same
quantity the block pipeline stores in its GAIA extension). Read-only; no spectrum is modified.
"""

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pyvo
from astropy.io import fits
from astropy.table import Table, vstack

from skysub.medians_computation.src.lvm_medians import gaia
from skysub.sky_subtraction import decomp_adapter as adapter, io
from skysub.sky_subtraction.decomp_adapter import synthetic_g
from skysub.sky_subtraction_block.lsf import slit_basis

SKY = ('SkyE', 'SkyW')
RATIO_EXCLUDE = 0.2
SIGMA = 3.0
SLIT_COUNT = 4
SAS = Path.home() / 'obs/sas/sdsswork'
GAIA_DIR = SAS / 'users/u6058164/gaia_fiber_matching_1.3.2/gaia/fibers'
SKYML = SAS / 'lvm/spectro/redux/ivan/1.4.0-alpha1/test'
OUT = Path(__file__).resolve().parent / 'outputs'


def gate(positions, lower, upper, expected):
    """Coverage decision of ``fit_supported_block`` before the solve (channel pixel validity not checked)."""
    positions = np.unique(positions)
    nominal = float(np.diff(np.unique(expected)).max())
    max_gap = float(np.diff(positions).max()) if len(positions) > 1 else upper - lower
    reason = ''
    if len(positions) < 2 * SLIT_COUNT:
        reason = 'insufficient_positions'
    else:
        basis, _ = slit_basis(positions, lower, upper, SLIT_COUNT)
        rank = np.linalg.matrix_rank(basis)
        if rank < SLIT_COUNT or np.linalg.cond(basis) > 1e3:
            reason = 'unidentified_slit_basis'
        elif positions.min() > lower or positions.max() < upper:
            reason = 'unsupported_slit_boundary'
        elif max_gap > 2 * nominal:
            reason = 'large_gap'
    return dict(n=len(positions), max_gap=max_gap, nominal_gap=nominal, edge_lo=bool(len(positions) and positions.min() <= lower),
                edge_hi=bool(len(positions) and positions.max() >= upper), adopted=not reason, reason=reason)


MAST_DR3 = 'https://mast.stsci.edu/vo-tap/api/v0.1/gaiadr3'
ARI = 'https://gaia.ari.uni-heidelberg.de/tap'
COLUMNS = ['source_id', 'ra', 'dec', 'phot_g_mean_mag', 'phot_g_mean_flux_over_error']


def mast_dr3_sources(slit, expnum):
    """Gaia DR3 at MAST by one cone per telescope, matched to fibers locally (as lvmsky 7743b45, Knox Long)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    service = pyvo.dal.TAPService(MAST_DR3)
    ra, dec = np.asarray(slit['ra'], float), np.asarray(slit['dec'], float)
    tel = np.char.strip(np.asarray(slit['telescope']).astype(str))
    good = np.isfinite(ra) & np.isfinite(dec) & ((ra != 0) | (dec != 0))
    aperture = gaia.APERTURE_ARCSEC / 3600
    found = []
    for name in np.unique(tel[good]):
        g = good & (tel == name)
        ra0, dec0 = np.median(ra[g]), np.median(dec[g])
        sep = np.hypot((ra[g] - ra0) * np.cos(np.radians(dec0)), dec[g] - dec0).max()
        cones = [(ra0, dec0, sep)] if sep <= 0.5 else [(r, d, 0.0) for r, d in zip(ra[g], dec[g])]
        for r0, d0, radius in cones:
            q = (f"SELECT {', '.join(COLUMNS)} FROM dbo.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
                 f"CIRCLE('ICRS', {r0:.10f}, {d0:.10f}, {radius + aperture + 1e-3:.10f}))")
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                t = service.run_sync(q, maxrec=1_000_000).to_table()
            if len(t) >= 100_000:
                raise RuntimeError(f'{name}: cone hit the row limit')
            found.append(t)
    stars = vstack([t for t in found if len(t)])
    stars = stars[np.unique(np.asarray(stars['source_id']), return_index=True)[1]]
    i_star, i_fib, _, _ = SkyCoord(ra[good] * u.deg, dec[good] * u.deg).search_around_sky(
        SkyCoord(np.asarray(stars['ra'], float) * u.deg, np.asarray(stars['dec'], float) * u.deg),
        gaia.APERTURE_ARCSEC * u.arcsec)
    out = Table(dict(expnum=np.full(len(i_star), expnum), fiberid=np.asarray(slit['fiberid'])[good][i_fib]))
    for c in COLUMNS:
        out[c] = np.asarray(stars[c])[i_star]
    return out


def ari_dr4_sources(slit, expnum):
    """The production upload join (``lvm_medians.gaia.QUERY``) with ``gaiadr3`` replaced by ``gaiadr4``."""
    up = Table(dict(expnum=np.full(len(slit), expnum), fiberid=np.asarray(slit['fiberid'], np.int64),
                    ra=np.asarray(slit['ra'], float), dec=np.asarray(slit['dec'], float)))
    query = gaia.QUERY.replace('gaiadr3.gaia_source', 'gaiadr4.gaia_source')
    return pyvo.dal.TAPService(ARI).run_async(query, uploads={'fibers': up}, maxrec=1_000_000).to_table()


def tap_photometry(path, frame, service):
    """``resolve_gaia`` fiber table built from Gaia sources of ``service`` ('mast-dr3' or 'ari-dr4')."""
    expnum = int(frame.header['EXPOSURE'])
    target = OUT / 'gaia_sources' / f'lvmGAIA-sources-{service}-{expnum:08d}.fits'
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.is_file():
        sources = Table.read(target)
    else:
        sources = (mast_dr3_sources if service == 'mast-dr3' else ari_dr4_sources)(frame.slit, expnum)
        sources.write(target)
    fibers = adapter.gaia_fiber_table(path, sources)
    observed, error, fraction = synthetic_g(frame.wave, frame.flux, frame.ivar, frame.mask)
    fibers['lvm_flux_plus_sky_g'], fibers['lvm_flux_plus_sky_g_err'] = observed, error
    fibers['lvm_flux_plus_sky_g_valid_fraction'] = fraction
    fibers['ratio_gaia_to_lvm_flux_plus_sky_g'] = np.divide(
        fibers['gaia_g_flux'], observed, out=np.full(len(frame.slit), np.nan), where=observed > 0)
    return fibers


def from_cframe(path, service='cache'):
    """``service``: 'cache' (lvmGAIA-fibers file, else MAST DR3), 'mast-dr3' or 'ari-dr4'."""
    frame = io.read_cframe(path)
    expnum = int(frame.header['EXPOSURE'])
    if service == 'cache' and (GAIA_DIR / f'lvmGAIA-fibers-{expnum:08d}.fits').is_file():
        phot = io.resolve_gaia(path, frame, GAIA_DIR, OUT / 'gaia_sources').fibers
    else:
        phot = tap_photometry(path, frame, 'mast-dr3' if service == 'cache' else service)
    # Per-pixel noise inside the G band, for the sensitivity column only.
    good = (frame.mask == 0) & (frame.ivar > 0)
    band = (frame.wave > 4000) & (frame.wave < 9000)
    sig = np.where(good[:, band], 1 / np.sqrt(np.where(good[:, band], frame.ivar[:, band], 1)), np.nan)
    phot['pixel_sigma_g'] = np.nanmedian(sig, axis=1)
    return frame.slit, phot, str(frame.header.get('DRPVER', '')).strip()


def from_skyml(path):
    with fits.open(path) as h:
        slit, phot = Table(h['SLITMAP'].data), Table(h['GAIA'].data)
        drp = str(h[0].header.get('DRPVER', '')).strip()
    assert np.array_equal(slit['fiberid'], phot['fiberid'])
    phot['pixel_sigma_g'] = np.nan
    return slit, phot, drp


def analyse(label, slit, phot):
    selection = io.select_fibers(slit, phot)
    current = np.zeros(len(slit), bool)
    for t in SKY:
        current[selection.indices[t]] = True
    tel = np.char.strip(np.asarray(slit['telescope']).astype(str))
    ratio = np.asarray(phot['ratio_gaia_to_lvm_flux_plus_sky_g'], float)
    gflux = np.asarray(phot['gaia_g_flux'], float)
    sigma = np.asarray(phot['lvm_flux_plus_sky_g_err'], float)
    nsrc = np.asarray(phot['n_gaia_sources'])
    eligible = selection.eligible
    excluded = eligible & (ratio > RATIO_EXCLUDE)
    detected = (nsrc > 0) & (gflux >= SIGMA * sigma)
    contaminated = eligible & ~excluded & detected
    clean = eligible & ~excluded & ~detected
    category = np.select([~eligible, excluded, contaminated, clean], ['unusable', 'excluded', 'contaminated', 'clean'], 'x')
    fibers = Table(dict(exposure=np.full(len(slit), label), fiberid=slit['fiberid'], spectrograph=slit['spectrographid'],
                        telescope=tel, n_gaia_sources=nsrc, gaia_g_mag=phot['gaia_g_mag'], gaia_g_flux=gflux,
                        sigma_g=sigma, gaia_over_sigma_g=gflux / sigma,
                        gaia_over_pixel_sigma=gflux / np.asarray(phot['pixel_sigma_g'], float),
                        ratio=ratio, category=category, current_selected=current))
    fibers = fibers[np.isin(tel, SKY)]
    rows = []
    fid = np.asarray(slit['fiberid'])
    for sp in sorted(set(slit['spectrographid'])):
        in_sp = np.asarray(slit['spectrographid']) == sp
        lower, upper = float(fid[in_sp].min()), float(fid[in_sp].max())
        sky = in_sp & np.isin(tel, SKY)
        row = dict(exposure=label, spectrograph=int(sp))
        for t in SKY:
            m = in_sp & (tel == t)
            for c in ('unusable', 'excluded', 'contaminated', 'clean'):
                row[f'{t}_{c}'] = int(np.sum(m & (category == c)))
            row[f'{t}_current'] = int(np.sum(m & current))
        for name, mask in (('a', current), ('b', clean), ('c', clean | contaminated)):
            g = gate(fid[sky & mask], lower, upper, fid[sky])
            row.update({f'{name}_{k}': v for k, v in g.items()})
        rows.append(row)
    return Table(rows=rows), fibers, {t: selection.diagnostics[t] for t in SKY}


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--cframe', nargs='*', default=[], help='label=path of an lvmCFrame')
    p.add_argument('--skyml', nargs='*', default=[], help='label=path of an lvmSFrame-skyml product (GAIA extension)')
    p.add_argument('--gaia', default='cache', choices=['cache', 'mast-dr3', 'ari-dr4'])
    p.add_argument('--tag', default='local', help='suffix of the output tables')
    a = p.parse_args()
    OUT.mkdir(exist_ok=True)
    blocks, fibers, meta = [], [], {}
    for kind, items in (('cframe', a.cframe), ('skyml', a.skyml)):
        for item in items:
            label, path = item.split('=', 1)
            slit, phot, drp = from_cframe(path, a.gaia) if kind == 'cframe' else from_skyml(path)
            b, f, diag = analyse(label, slit, phot)
            blocks.append(b)
            fibers.append(f)
            meta[label] = dict(source=kind, path=path, drpver=drp, selection=diag)
            print(label, kind, drp, flush=True)
    vstack(blocks).write(OUT / f'block_stats_{a.tag}.csv', overwrite=True)
    vstack(fibers).write(OUT / f'sky_fibers_{a.tag}.csv', overwrite=True)
    (OUT / f'inputs_{a.tag}.json').write_text(json.dumps(meta, indent=1, default=str))


if __name__ == '__main__':
    main()
