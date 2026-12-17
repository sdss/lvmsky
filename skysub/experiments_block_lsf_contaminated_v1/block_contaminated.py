"""Block R/Z LSF from clean and Gaia-contaminated Sky fibers (study driver; the package is not changed).

Sky fibers of a usable arm (``io.select_fibers`` eligibility) are split by the Gaia ratio
(Gaia G flux / observed G flux of the fiber):
  excluded      ratio > 1/5            not used,
  contaminated  1/100 < ratio <= 1/5   own decomposition, see below,
  clean         ratio <= 1/100         telescope-median coefficients, as in production.

Contaminated fiber: the telescope's median decomposition model with the Moon, Zodi and diffuse coefficients
held at the median values, all line coefficients (OH, atomic, O I recombination, O2) refitted, plus an
additive cubic B-spline in wavelength (knot spacing ``SPLINE_SPACING``) that absorbs the star.  All
coefficients, the spline's included, are nonnegative (``_fit_design``); a B-spline with nonnegative
coefficients is nonnegative everywhere, as the flux of a star is.  The spline then enters the block fit
as a fixed additive term (the fiber's flux minus the spline).

Iteration: fit contaminated fibers with the median LSF -> fit the blocks -> refit contaminated fibers
with the block LSF at their slit position -> refit the blocks, until the Sky-fiber FWHM changes by less
than ``TOLERANCE`` (relative) or ``MAX_ITERATIONS`` block fits are done.

Coverage gate (``new`` mode): >= 8 positions, slit basis rank 4 / condition <= 1e3, a fiber among the
``EDGE`` outermost Sky fibers at each end, maximum gap <= 2x the physical Sky-fiber spacing.  Otherwise,
and on solver failure, ``fit_supported_block`` decides (Science-median reference fallback).

FWHM guard (``new`` mode): a fitted block whose FWHM at any fiber of the spectrograph (Science, SkyE,
SkyW) differs from the median LSF of that telescope type by more than ``FWHM_GUARD`` (relative, any R or Z
pixel) is replaced by the Science-median reference, as a failed coverage gate is.

``production`` mode repeats the production block fit (``selected_fiberids`` of the preparation, median
coefficients, ``fit_supported_block`` gate); it checks this driver against stored block products.

Inputs are the native CFrame arrays; nothing is resampled.  The FWHM ratio block/median uses
``science._fwhm_rows`` (the production FWHM of block profiles) and ``rendering.fwhm_grid`` for the
median LSF of the same telescope type.
"""

import argparse
import json
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy.interpolate import BSpline

from skysub.sky_subtraction import decomp_adapter as adapter
from skysub.sky_subtraction import pipeline as common
from skysub.sky_subtraction.io import read_cframe, select_fibers
from skysub.sky_subtraction.product import file_identity
from skysub.sky_subtraction.reconstruction import SkyMLReconstructor
from skysub.sky_subtraction.ml import protection_velocities
from skysub.sky_subtraction.rendering import arm_sky, exposure_line_masks, fwhm_grid
from skysub.sky_subtraction.settings import SETTINGS
from skysub.sky_subtraction_block.lsf import (FIT_CHANNELS, _sample_pixels, channel_tensors, component_matrices,
                                              evaluate_block, fit_block, fit_supported_block, resize_state, slit_basis,
                                              survey_references)
from skysub.sky_subtraction_block.pipeline import failed_arms
from skysub.sky_subtraction_block.science import _fwhm_rows, evaluate_science

CLEAN_RATIO = 0.01
EXCLUDE_RATIO = 0.2
SPLINE_SPACING = 500.0  # Angstrom between cubic B-spline knots of the contaminated-fiber term
EDGE = 3
MAX_ITERATIONS = 4
TOLERANCE = 0.01
FWHM_GUARD = 0.5
OFFSET_COUNT, WAVE_COUNT, SLIT_COUNT = 11, 4, 4  # production defaults
LINE_FAMILIES = ('oh', 'atom', 'orc', 'o2')
FIXED_FAMILIES = ('moon', 'zodi', 'diffuse')
OUT = Path(__file__).resolve().parent / 'outputs'


def spline_rows(wave, spacing=SPLINE_SPACING):
    """Cubic B-spline basis over the whole native grid, rows = basis functions."""
    n = max(1, int(np.ceil((wave[-1] - wave[0]) / spacing)))
    knots = np.r_[[wave[0]] * 3, np.linspace(wave[0], wave[-1], n + 1), [wave[-1]] * 3]
    return BSpline.design_matrix(wave, knots, 3).toarray().T


def fit_contaminated(model, matrices, coef0, flux, ivar, mask, spline):
    """Line coefficients and spline term of one fiber; continuum families fixed at ``coef0``."""
    sl = model._component_slices(matrices)
    fixed = sum(coef0[sl[k]] @ matrices[k] for k in FIXED_FAMILIES)
    lines = np.vstack([matrices[k] for k in LINE_FAMILIES])
    good = (mask == 0) & np.isfinite(flux) & np.isfinite(ivar) & (ivar > 0)
    nl = len(lines)
    result = model._fit_design(np.vstack([lines, spline]), np.where(good, flux - fixed, 0), np.where(good, ivar, 0))
    if str(result['status']) not in ('Solved', 'AlmostSolved') or not np.isfinite(result['coef']).all():
        raise RuntimeError(f"contaminated-fiber QP: {result['status']}")
    coef = np.array(coef0, copy=True)
    index = np.concatenate([np.arange(sl[k].start, sl[k].stop) for k in LINE_FAMILIES])
    coef[index] = result['coef'][:nl]
    return coef, result['coef'][nl:] @ spline, float(result['reduced_chi2'])


def relaxed_gate(positions, lower, upper, expected):
    positions, sky = np.unique(positions), np.sort(np.unique(expected))
    if len(positions) < 2 * SLIT_COUNT:
        return 'insufficient_independent_sky_positions'
    basis, _ = slit_basis(positions, lower, upper, SLIT_COUNT)
    if np.linalg.matrix_rank(basis) < SLIT_COUNT or np.linalg.cond(basis) > 1e3:
        return 'unidentified_slit_basis'
    if positions.min() > sky[EDGE - 1] or positions.max() < sky[-EDGE]:
        return 'unsupported_slit_boundary'
    if np.diff(positions).max() > 2 * np.diff(sky).max():
        return 'large_sky_coverage_gap'
    return ''


def fit_blocks(samples, slit, template, relaxed):
    tel = np.char.strip(np.asarray(slit['telescope']).astype(str))
    fid = np.asarray(slit['fiberid'])
    blocks = {}
    for sp in sorted(set(slit['spectrographid'])):
        in_sp = np.asarray(slit['spectrographid']) == sp
        lower, upper = float(fid[in_sp].min()), float(fid[in_sp].max())
        expected = fid[in_sp & np.isin(tel, common.SKY_ARMS)]
        mine = [s for s in samples if s['spectrograph'] == sp]
        for ch in FIT_CHANNELS:
            no, nw = template.coefficients[ch].shape
            usable = [s for s in mine if _sample_pixels(s, ch)[3].sum() > no * nw]
            reason = relaxed_gate([s['position'] for s in usable], lower, upper, expected) if relaxed else 'strict'
            coefficient = None
            if not reason:
                try:
                    coefficient, knots, qa = fit_block(usable, template, ch, lower, upper, SLIT_COUNT)
                    qa.update(adopted=True, fallback_reason='', gate='relaxed')
                except (RuntimeError, ValueError):
                    coefficient = None
            if coefficient is None:
                coefficient, knots, qa = fit_supported_block(mine, template, ch, lower, upper, SLIT_COUNT,
                                                             expected_positions=expected)
                qa['gate'] = 'production'
                if relaxed and reason:
                    qa['relaxed_reason'] = reason
            blocks[(int(sp), ch)] = dict(coef=coefficient, slit_knots=knots, qa=qa,
                                         wave_knots=np.array(template.knot_vectors[ch], float),
                                         wave_degree=int(template.degrees[ch]))
    return blocks


def block_fwhm(blocks, base, slit, rows, wave, channel):
    """``(take, FWHM rows)`` of the block profiles at ``rows`` (production ``_fwhm_rows``)."""
    coefficients = []
    for i in rows:
        b = blocks[(int(slit['spectrographid'][i]), channel)]
        weights = BSpline.design_matrix([float(slit['fiberid'][i])], b['slit_knots'], 3).toarray()[0]
        coefficients.append(np.einsum('kqs,s->kq', b['coef'], weights))
    state = evaluate_block(base, blocks, int(slit['spectrographid'][rows[0]]), float(slit['fiberid'][rows[0]]))
    return _fwhm_rows(state, np.asarray(coefficients), wave, channel, SETTINGS.fwhm_probes)


def fallback(block, template, channel, reason):
    """Science-median reference on the block's slit basis (as ``fit_supported_block`` falls back)."""
    block['coef'] = np.repeat(template.coefficients[channel][:, :, None], SLIT_COUNT, axis=2)
    block['qa'].update(adopted=False, status='ReferenceFallback', fallback_reason=reason)


def fwhm_ratios(blocks, templates, slit, rows, wave, tel):
    """``{channel: (take, FWHM_block / FWHM_median of the fiber's telescope type)}`` for ``rows``."""
    out = {}
    for ch in FIT_CHANNELS:
        take, width = block_fwhm(blocks, templates['Sci'], slit, rows, wave, ch)
        median = {lab: fwhm_grid(templates[lab], wave)[take] for lab in set(tel[rows])}
        out[ch] = (take, width / np.stack([median[tel[i]] for i in rows]))
    return out


def block_metrics(blocks, ratios, slit, rows, tel):
    """Per block and telescope type: median FWHM ratio and largest pixel deviation (proposed header metrics)."""
    spectrograph = np.asarray(slit['spectrographid'])[rows]
    out = {}
    for (sp, ch), _ in blocks.items():
        values = {}
        for lab in ('Sci', 'SkyE', 'SkyW'):
            q = ratios[ch][1][(spectrograph == sp) & (tel[rows] == lab)]
            values[f'ratio_median_{lab}'] = float(np.median(q)) if q.size else np.nan
            values[f'max_deviation_{lab}'] = float(np.abs(q - 1).max()) if q.size else np.nan
        out[(sp, ch)] = values
    return out


LINE_WINDOWS = (5577.3, 6300.3, 6863.9, 7316.3, 7913.7, 8399.2, 8430.2, 8885.8, 9375.9)  # Angstrom, +-12 A


def render_cutouts(r, blocks, slit, wave, flux, ivar, mask, header, templates, failed, med_coef):
    """Production sky of Science (``evaluate_science``) and Sky rows (median model, block R/Z, survey B), cut to
    +-12 A around ``LINE_WINDOWS``; native pixels, CFrame flux units."""
    r.settings = replace(r.settings, residual_max_angstrom=SETTINGS.residual_max_angstrom,
                         residual_line_protection=SETTINGS.residual_line_protection)
    velocities = list(protection_velocities(*adapter.telescope_coords(header, 'Sci')))
    r.lines = exposure_line_masks(wave, templates['Sci'], velocities, r.settings)
    if failed:
        r.arms = [a for a, lab in zip(r.arms, r.arm_labels) if lab not in failed]
        r.arm_labels = [lab for lab in r.arm_labels if lab not in failed]
    tel = np.char.strip(np.asarray(slit['telescope']).astype(str))
    good = np.asarray(slit['fibstatus']) == 0
    science = np.flatnonzero((tel == 'Sci') & good)
    lsf_row = {int(v): j for j, v in enumerate(r.h['LSF_FIBERS'].data['input_row'])}
    sky, _, _ = evaluate_science(r, blocks, slit, science, lsf_row)
    arm_rows = np.flatnonzero(np.isin(tel, [a for a in common.SKY_ARMS if a not in failed]) & good)
    references = survey_references(r.provenance, np.asarray(slit['fiberid'])[arm_rows], wave)
    for i in arm_rows:
        state = evaluate_block(references[int(slit['fiberid'][i])], blocks, int(slit['spectrographid'][i]),
                               float(slit['fiberid'][i]))
        sky[i] = arm_sky(r.model(tel[i]), med_coef[tel[i]], state)
    keep = np.zeros(len(wave), bool)
    for center in LINE_WINDOWS:
        keep |= np.abs(wave - center) <= 12
    rows = np.concatenate([science, arm_rows])
    return dict(rows=rows, fiberid=np.asarray(slit['fiberid'])[rows], telescope=tel[rows],
                spectrograph=np.asarray(slit['spectrographid'])[rows], wave=wave[keep], flux=flux[rows][:, keep].astype('f4'),
                sky=sky[rows][:, keep].astype('f4'), ivar=ivar[rows][:, keep].astype('f4'), mask=mask[rows][:, keep])


def check_identity(cframe, provenance):
    stat, stored = file_identity(cframe), provenance.get('input_stat') or {}
    if stat['size'] != stored.get('size') or abs(stat['mtime_ns'] - stored.get('mtime_ns', 0)) > 1e9:
        raise ValueError(f'{cframe} is not the input of the preparation: {stat} vs {stored}')


def run(seed, cframe, mode, label, render=False):
    started = time.perf_counter()
    sky_extinction = str(fits.getheader(seed).get('SKYEXT', 'DRP')).strip().lower()
    header, slit, wave, flux, ivar, mask, _ = read_cframe(cframe, sky_extinction)
    timing = {}
    with SkyMLReconstructor(seed, cframe=cframe) as r:
        check_identity(cframe, r.provenance)
        templates = {lab: r.state('MED_', r.labels.index(lab)) for lab in r.labels}
        medians = (r.wave, {lab: np.asarray(r.h['MED_FLUX'].data[r.labels.index(lab)], float) for lab in common.SKY_ARMS},
                   r.h['MED_META'].data[0])
        failed = failed_arms(r.provenance, medians)
        arms = [a for a in common.SKY_ARMS if a not in failed]
        gaia = Table(r.h['GAIA'].data)
        if not np.array_equal(gaia['fiberid'], slit['fiberid']):
            raise ValueError('GAIA rows differ from SLITMAP')
        fit_mask = r.h['MED_FIT_MASK'].data.astype(bool)
        med_coef = {lab: np.asarray(r.h['MED_COEF'].data[r.labels.index(lab)], float) for lab in r.labels}
        models = {lab: r.model(lab) for lab in arms}
        tel = np.char.strip(np.asarray(slit['telescope']).astype(str))
        fid = np.asarray(slit['fiberid'])
        ratio = np.nan_to_num(np.asarray(gaia['ratio_gaia_to_lvm_flux_plus_sky_g'], float), nan=np.inf)
        nsrc = np.asarray(gaia['n_gaia_sources'])
        eligible = select_fibers(slit, gaia).eligible
        sky = np.isin(tel, arms) & eligible
        category = np.full(len(slit), '', dtype='U12')
        if mode == 'production':
            chosen = set().union(*(r.provenance['selected_fiberids'][a] for a in arms))
            category[np.isin(fid, list(chosen)) & np.isin(tel, arms)] = 'clean'
        else:
            category[sky & (ratio > EXCLUDE_RATIO)] = 'excluded'
            category[sky & (ratio <= EXCLUDE_RATIO) & ((nsrc == 0) | (ratio <= CLEAN_RATIO))] = 'clean'
            category[sky & (category == '')] = 'contaminated'
        clean, contaminated = np.flatnonzero(category == 'clean'), np.flatnonzero(category == 'contaminated')
        block_templates = {lab: resize_state(s, OFFSET_COUNT, WAVE_COUNT) for lab, s in templates.items()}
        shared = {lab: component_matrices(models[lab], templates[lab]) for lab in arms}
        factor = common.FACTOR

        def sample(i, coef, spline):
            lab = tel[i]
            fm = mask[i].copy()
            fm[fit_mask] |= 1
            return dict(position=float(fid[i]), spectrograph=int(slit['spectrographid'][i]), wave=wave,
                        flux=flux[i] * factor - spline, ivar=ivar[i] / factor**2, mask=fm,
                        designs=channel_tensors(models[lab], coef, block_templates[lab], shared[lab]))

        t = time.perf_counter()
        clean_samples = [sample(i, med_coef[tel[i]], 0.0) for i in clean]
        timing['clean_tensor_seconds'] = time.perf_counter() - t
        spline = spline_rows(wave)
        sky_rows = np.flatnonzero(np.isin(tel, arms) & (np.asarray(slit['fibstatus']) == 0))
        history, fibers, blocks, previous = [], {}, None, None
        for iteration in range(MAX_ITERATIONS if len(contaminated) else 1):
            t = time.perf_counter()
            extra = []
            for i in contaminated:
                lab = tel[i]
                matrices = shared[lab] if blocks is None else component_matrices(
                    models[lab], evaluate_block(templates[lab], blocks, int(slit['spectrographid'][i]), float(fid[i])))
                try:
                    coef, term, chi2 = fit_contaminated(models[lab], matrices, med_coef[lab], flux[i] * factor,
                                                        ivar[i] / factor**2, np.where(fit_mask, 1, mask[i]), spline)
                    fibers[int(i)] = dict(status='fitted', reduced_chi2=chi2, spline_median=float(np.median(term)) / factor)
                    extra.append(sample(i, coef, term))
                except (RuntimeError, ValueError) as error:
                    fibers[int(i)] = dict(status=f'failed: {error}', reduced_chi2=np.nan, spline_median=np.nan)
            fit_seconds = time.perf_counter() - t
            t = time.perf_counter()
            blocks = fit_blocks(clean_samples + extra, slit, block_templates['Sci'], relaxed=mode == 'new')
            block_seconds = time.perf_counter() - t
            width = np.concatenate([block_fwhm(blocks, templates['Sci'], slit, sky_rows, wave, ch)[1] for ch in FIT_CHANNELS],
                                   axis=1)
            change = np.nan if previous is None else float(np.nanmax(np.abs(width / previous - 1)))
            history.append(dict(iteration=iteration, contaminated_fit_seconds=fit_seconds, block_seconds=block_seconds,
                                max_relative_fwhm_change=change,
                                adopted=[f"SP{sp}{ch}:{bool(b['qa']['adopted'])}" for (sp, ch), b in blocks.items()]))
            print(label, history[-1], flush=True)
            if previous is not None and change < TOLERANCE:
                break
            previous = width
        # FWHM of every usable fiber row against the median LSF of its telescope type; 50% guard per block.
        rows = np.flatnonzero(np.isin(tel, ['Sci', *arms]) & (np.asarray(slit['fibstatus']) == 0))
        ratios = fwhm_ratios(blocks, templates, slit, rows, wave, tel)
        if mode == 'new':
            spectrograph = np.asarray(slit['spectrographid'])[rows]
            for (sp, ch), b in blocks.items():
                worst = float(np.abs(ratios[ch][1][spectrograph == sp] - 1).max())
                b['qa']['fwhm_guard_max_deviation'] = worst
                if b['qa']['adopted'] and worst > FWHM_GUARD:
                    fallback(b, block_templates['Sci'], ch, f'fwhm_guard: {worst:.3f} > {FWHM_GUARD}')
            if any(b['qa'].get('fallback_reason', '').startswith('fwhm_guard') for b in blocks.values()):
                ratios = fwhm_ratios(blocks, templates, slit, rows, wave, tel)
        summary = []
        for ch in FIT_CHANNELS:
            for j, i in enumerate(rows):
                q = ratios[ch][1][j]
                summary.append(dict(fiberid=int(fid[i]), spectrograph=int(slit['spectrographid'][i]), telescope=tel[i],
                                    category=category[i] or ('science' if tel[i] == 'Sci' else 'not_used'), channel=ch,
                                    ratio_median=float(np.median(q)), ratio_min=float(q.min()), ratio_max=float(q.max()),
                                    max_abs_dev=float(np.abs(q - 1).max())))
        metrics = block_metrics(blocks, ratios, slit, rows, tel)
        if render:
            t = time.perf_counter()
            cutouts = render_cutouts(r, blocks, slit, wave, flux, ivar, mask, header, templates, failed, med_coef)
            timing['render_seconds'] = time.perf_counter() - t
    timing['total_seconds'] = time.perf_counter() - started
    OUT.mkdir(exist_ok=True)
    stem = OUT / f'{label}_{mode}'
    Table(rows=summary).write(f'{stem}_fwhm_ratio.csv', overwrite=True)
    np.savez_compressed(f'{stem}_fwhm_ratio.npz', rows=rows, fiberid=fid[rows], telescope=tel[rows],
                        **{f'take_{c}': ratios[c][0] for c in FIT_CHANNELS},
                        **{f'ratio_{c}': ratios[c][1].astype('f4') for c in FIT_CHANNELS})
    np.savez_compressed(f'{stem}_blocks.npz', **{f'SP{sp}{ch}_{k}': b[k] for (sp, ch), b in blocks.items()
                                                for k in ('coef', 'slit_knots', 'wave_knots')})
    fiber_table = Table(dict(fiberid=fid, spectrograph=slit['spectrographid'], telescope=tel, category=category,
                             gaia_ratio=np.where(np.isfinite(ratio), ratio, np.nan)))
    fiber_table = fiber_table[np.isin(tel, common.SKY_ARMS)]
    fiber_table['fit_status'] = [fibers.get(int(i), {}).get('status', '') for i in np.flatnonzero(np.isin(tel, common.SKY_ARMS))]
    fiber_table['reduced_chi2'] = [fibers.get(int(i), {}).get('reduced_chi2', np.nan)
                                   for i in np.flatnonzero(np.isin(tel, common.SKY_ARMS))]
    fiber_table.write(f'{stem}_sky_fibers.csv', overwrite=True)
    if render:
        np.savez_compressed(f'{stem}_cutouts.npz', **cutouts)
    block_qa = Table(rows=[dict(spectrograph=sp, channel=ch, adopted=bool(b['qa']['adopted']),
                                fallback_reason=str(b['qa'].get('fallback_reason', '')), gate=b['qa'].get('gate', ''),
                                relaxed_reason=b['qa'].get('relaxed_reason', ''), n_fibers=int(b['qa'].get('n_fibers', -1)),
                                chi2_per_pixel=float(b['qa'].get('chi2_per_pixel', np.nan)),
                                fwhm_guard_max_deviation=float(b['qa'].get('fwhm_guard_max_deviation', np.nan)),
                                **metrics[(sp, ch)])
                           for (sp, ch), b in blocks.items()])
    block_qa.write(f'{stem}_block_qa.csv', overwrite=True)
    Path(f'{stem}_run.json').write_text(json.dumps(dict(
        seed=str(seed), cframe=str(cframe), mode=mode, failed_arms=failed, counts={c: int(np.sum(category == c)) for c in
        ('clean', 'contaminated', 'excluded')}, history=history, timing=timing,
        converged=bool(len(contaminated) == 0 or (len(history) > 1 and history[-1]['max_relative_fwhm_change'] < TOLERANCE)),
        settings=dict(clean_ratio=CLEAN_RATIO, exclude_ratio=EXCLUDE_RATIO, spline_spacing_angstrom=SPLINE_SPACING,
                      spline_basis=len(spline), spline_sign='nonnegative', edge=EDGE, max_iterations=MAX_ITERATIONS,
                      tolerance=TOLERANCE, fwhm_guard=FWHM_GUARD)),
        indent=1, default=str))
    print(label, mode, block_qa, timing, flush=True)
    return blocks


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('seed', help='SkyML preparation or block product of the exposure')
    p.add_argument('cframe')
    p.add_argument('--label', required=True)
    p.add_argument('--mode', choices=['new', 'production'], default='new')
    p.add_argument('--render', action='store_true', help='render the sky and save line-window cutouts')
    a = p.parse_args()
    run(a.seed, a.cframe, a.mode, a.label, a.render)


if __name__ == '__main__':
    main()
