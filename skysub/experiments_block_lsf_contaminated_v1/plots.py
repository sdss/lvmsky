"""Figures of FWHM_block / FWHM_median per fiber (outputs of ``block_contaminated.py``).

ratio = FWHM of the block LSF at the fiber / FWHM of the median-decomposition LSF of the same telescope type
(Science median for Science fibers, SkyE / SkyW median for Sky fibers), on the native pixels of R and Z.
"""

import sys
from pathlib import Path

import matplotlib
import numpy as np
from astropy.table import Table

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path(__file__).resolve().parent / 'outputs'
FIG = OUT / 'figures'
COLORS = {'Sci': '0.45', 'SkyE': 'tab:blue', 'SkyW': 'tab:orange'}
CHANNELS = ('R', 'Z')
WAVE0, DWAVE = 3600.0, 0.5  # CFrame WAVE: 3600 + 0.5 i Angstrom (checked against the take indices below)


def load(label, mode):
    d = np.load(OUT / f'{label}_{mode}_fwhm_ratio.npz')
    return d, Table.read(OUT / f'{label}_{mode}_fwhm_ratio.csv'), Table.read(OUT / f'{label}_{mode}_sky_fibers.csv')


def maps(label, mode):
    d, _, _ = load(label, mode)
    tel, fid = d['telescope'], d['fiberid']
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), gridspec_kw=dict(width_ratios=[2, 1, 1]), constrained_layout=True)
    for row, ch in enumerate(CHANNELS):
        take = np.flatnonzero(d[f'take_{ch}']) if d[f'take_{ch}'].dtype == bool else np.arange(*d[f'take_{ch}'][:2])
        wave = WAVE0 + DWAVE * take
        image = 100 * (d[f'ratio_{ch}'] - 1)
        for col, t in enumerate(('Sci', 'SkyE', 'SkyW')):
            ax = axes[row, col]
            sel = np.flatnonzero(tel == t)
            mesh = ax.imshow(image[sel], aspect='auto', origin='lower', cmap='RdBu_r', vmin=-10, vmax=10,
                             extent=[wave[0], wave[-1], 0, len(sel)], interpolation='nearest')
            for boundary in (648, 1296):
                k = np.searchsorted(fid[sel], boundary, side='right')
                ax.axhline(k, color='k', lw=0.6)
            ax.set_title(f'{t} {ch}: SP1 | SP2 | SP3 (rows in fiberid order)', fontsize=9)
            ax.set_xlabel('Wavelength [A]')
            if col == 0:
                ax.set_ylabel('Fiber row (SLITMAP order)')
        fig.colorbar(mesh, ax=axes[row, :], label='FWHM block / FWHM median - 1 [%]', shrink=0.9)
    fig.suptitle(f'Exposure {label}, {mode}: block LSF FWHM relative to the median LSF of the same telescope type '
                 '(colour scale +-10%, saturated beyond)')
    fig.savefig(FIG / f'{label}_{mode}_fwhm_ratio_map.png', dpi=110)
    plt.close(fig)


def fibers(label, mode):
    _, t, sky = load(label, mode)
    contaminated = set(sky['fiberid'][sky['category'] == 'contaminated'])
    fig, axes = plt.subplots(2, 2, figsize=(14, 7), sharex=True, constrained_layout=True)
    for col, ch in enumerate(CHANNELS):
        g = t[t['channel'] == ch]
        for tel, color in COLORS.items():
            h = g[g['telescope'] == tel]
            if not len(h):
                continue
            cont = np.isin(h['fiberid'], list(contaminated))
            for row, (key, scale) in enumerate((('ratio_median', 1), ('max_abs_dev', 100))):
                ax = axes[row, col]
                ms = 2 if tel == 'Sci' else 5
                ax.plot(h['fiberid'][~cont], scale * h[key][~cont], 'o', ms=ms, color=color, label=f'{tel}' + ('' if tel == 'Sci' else ' clean / not used'))
                if cont.any():
                    ax.plot(h['fiberid'][cont], scale * h[key][cont], 'o', ms=7, mfc='none', mec=color, mew=1.5,
                            label=f'{tel} contaminated (Gaia 1/100-1/5)')
        axes[0, col].axhline(1, color='k', lw=0.6)
        axes[0, col].set_ylabel('median over pixels of FWHM block / median')
        axes[1, col].axhline(30, color='crimson', ls='--', lw=1, label='30% (proposed fallback)')
        axes[1, col].set_ylabel('max over pixels |ratio - 1| [%]')
        axes[1, col].set_yscale('log')
        axes[1, col].set_xlabel('fiberid (slit position)')
        axes[0, col].set_title(f'{ch} channel')
        for ax in axes[:, col]:
            for boundary in (648.5, 1296.5):
                ax.axvline(boundary, color='k', lw=0.5, ls=':')
    axes[1, 1].legend(fontsize=7, loc='upper left', bbox_to_anchor=(1.01, 1))
    fig.suptitle(f'Exposure {label}, {mode}: per-fiber FWHM ratio, level (top) and largest deviation (bottom)')
    fig.savefig(FIG / f'{label}_{mode}_fwhm_ratio_fibers.png', dpi=110)
    plt.close(fig)


def examples(label, mode):
    d, t, sky = load(label, mode)
    tel, fid = d['telescope'], d['fiberid']
    picks = []
    worst = t[t['channel'] == 'R']
    for want in ('Sci', 'SkyE', 'SkyW'):
        g = worst[worst['telescope'] == want]
        picks.append((want, int(g['fiberid'][np.argmax(g['max_abs_dev'])]), 'largest R deviation'))
    sci = worst[worst['telescope'] == 'Sci']
    picks.append(('Sci', int(sci['fiberid'][np.argmin(np.abs(sci['fiberid'] - 972))]), 'mid-slit'))
    cont = sky[sky['category'] == 'contaminated']
    if len(cont):
        k = int(np.argmax(cont['gaia_ratio']))
        picks.append((str(cont['telescope'][k]), int(cont['fiberid'][k]), f"contaminated, Gaia ratio {cont['gaia_ratio'][k]:.3f}"))
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.5), constrained_layout=True)
    for ax, ch in zip(axes, CHANNELS):
        take = np.flatnonzero(d[f'take_{ch}']) if d[f'take_{ch}'].dtype == bool else np.arange(*d[f'take_{ch}'][:2])
        wave = WAVE0 + DWAVE * take
        for t_, f_, why in picks:
            j = np.flatnonzero((fid == f_) & (tel == t_))[0]
            ax.plot(wave, d[f'ratio_{ch}'][j], lw=1, label=f'{t_} fiber {f_} ({why})')
        ax.axhline(1, color='k', lw=0.6)
        ax.set_xlabel('Wavelength [A]')
        ax.set_ylabel('FWHM block / FWHM median (same telescope type)')
        ax.set_title(f'{ch} channel')
    axes[1].legend(fontsize=7)
    fig.suptitle(f'Exposure {label}, {mode}: selected fibers')
    fig.savefig(FIG / f'{label}_{mode}_fwhm_ratio_examples.png', dpi=110)
    plt.close(fig)


def compare(label):
    """Control: FWHM of the new block against the production block (same median denominator)."""
    a, _, _ = load(label, 'new')
    b, _, _ = load(label, 'production')
    out = {}
    for ch in CHANNELS:
        r = a[f'ratio_{ch}'] / b[f'ratio_{ch}'] - 1
        out[ch] = (float(np.median(np.abs(r))), float(np.abs(r).max()))
    return out


def statistics(labels):
    """Distribution of FWHM block / FWHM median over all fibers and pixels (FWHM, not pixel units)."""
    rows = []
    fig, axes = plt.subplots(2, 2, figsize=(14, 8), constrained_layout=True)
    styles = {'Sci': '-', 'SkyE': '--', 'SkyW': ':'}
    colors = dict(zip(labels, ('tab:red', 'tab:green', 'tab:purple', 'tab:brown')))
    for col, ch in enumerate(CHANNELS):
        for label in labels:
            d, t, _ = load(label, 'new')
            dev = np.abs(d[f'ratio_{ch}'] - 1)
            for tel in ('Sci', 'SkyE', 'SkyW'):
                sel = d['telescope'] == tel
                level = t[(t['channel'] == ch) & (t['telescope'] == tel)]['ratio_median']
                pix = np.sort(dev[sel].ravel())
                axes[0, col].hist(100 * (np.asarray(level) - 1), bins=np.arange(-5, 6, 0.25), histtype='step',
                                  ls=styles[tel], color=colors[label], label=f'{label} {tel}')
                axes[1, col].plot(100 * pix, 1 - np.arange(pix.size) / pix.size, ls=styles[tel], color=colors[label],
                                  label=f'{label} {tel}')
                q = np.percentile(dev[sel], [50, 90, 99, 99.9, 100])
                rows.append(dict(exposure=label, channel=ch, telescope=tel, fibers=int(sel.sum()),
                                 fiber_median_ratio_min=float(np.min(level)), fiber_median_ratio_max=float(np.max(level)),
                                 **{f'pixel_dev_p{k}': float(v) for k, v in zip(('50', '90', '99', '99.9', '100'), q)},
                                 fraction_pixels_over_10pct=float((dev[sel] > 0.10).mean())))
        axes[0, col].set_xlabel('per-fiber median over pixels of (FWHM block / FWHM median - 1) [%]')
        axes[0, col].set_ylabel('fibers')
        axes[0, col].set_title(f'{ch} channel: level per fiber')
        axes[1, col].set_yscale('log')
        axes[1, col].set_ylim(1e-6, 1.2)
        for limit, name in ((30, '30%'), (50, '50% guard')):
            axes[1, col].axvline(limit, color='crimson', lw=0.8, ls='--' if limit == 50 else ':')
            axes[1, col].text(limit, 0.5, name, color='crimson', fontsize=8, rotation=90, ha='right')
        axes[1, col].set_xlabel('|FWHM block / FWHM median - 1| per pixel [%]')
        axes[1, col].set_ylabel('fraction of fiber pixels above')
        axes[1, col].set_title(f'{ch} channel: all fibers x native pixels')
    axes[0, 1].legend(fontsize=7, ncol=3)
    fig.suptitle('FWHM of the block LSF relative to the median LSF of the same telescope type (new method; '
                 'Science 1801 fibers per exposure, Sky 54+54 rows)')
    fig.savefig(FIG / 'statistics_fwhm_ratio.png', dpi=110)
    plt.close(fig)
    table = Table(rows=rows)
    table.write(OUT / 'statistics_fwhm_ratio.csv', overwrite=True)
    return table


CORE, WING = 3.0, 4.0  # Angstrom: line core half width; baseline from |dlambda| > WING inside the +-12 A window
LINES = (5577.3, 6300.3, 6863.9, 7316.3, 7913.7, 8430.2, 8885.8, 9375.9)


def _windows(c):
    """Per line: wavelength, and per Science/Sky row the baseline-removed residual and its error (CFrame units)."""
    wave = c['wave']
    good = (c['mask'] == 0) & (c['ivar'] > 0)
    out = {}
    for line in LINES:
        k = np.abs(wave - line) <= 12
        w, f, s, g = wave[k], c['flux'][:, k].astype(float), c['sky'][:, k].astype(float), good[:, k]
        centre = w[np.argmax(np.nanmedian(s, 0))]
        r = np.where(g, f - s, np.nan)
        base = np.nanmedian(np.where(np.abs(w - centre) > WING, r, np.nan), axis=1)
        err = np.where(g, 1 / np.sqrt(np.where(g, c['ivar'][:, k], 1)), np.nan)
        out[line] = dict(w=w, centre=centre, r=r - base[:, None], err=err, sky=s - np.nanmedian(
            np.where(np.abs(w - centre) > WING, s, np.nan), axis=1)[:, None])
    return out


def residual_metrics(label, mode):
    """Per fiber and line: sum over the core (|dlambda| <= CORE) of the baseline-removed residual, as a fraction of
    the sky line flux there (signed and absolute), and the core chi2 per pixel with the CFrame IVAR."""
    c = np.load(OUT / f'{label}_{mode}_cutouts.npz')
    rows = []
    for line, v in _windows(c).items():
        core = np.abs(v['w'] - v['centre']) <= CORE
        line_flux = np.nansum(v['sky'][:, core], 1)
        for j in range(len(c['rows'])):
            r = v['r'][j, core]
            if np.isnan(r).mean() > 0.3 or line_flux[j] <= 0:
                continue
            rows.append(dict(fiberid=int(c['fiberid'][j]), telescope=str(c['telescope'][j]),
                             spectrograph=int(c['spectrograph'][j]), line=line,
                             signed_fraction=float(np.nansum(r) / line_flux[j]),
                             abs_fraction=float(np.nansum(np.abs(r)) / line_flux[j]),
                             chi2_per_pixel=float(np.nanmean((r / v['err'][j, core]) ** 2))))
    t = Table(rows=rows)
    t.write(OUT / f'{label}_{mode}_line_residuals.csv', overwrite=True)
    return t


def residual_profiles(label, modes=('production', 'new')):
    """Mean Science residual (observed - sky, baseline removed) around sky lines, per spectrograph, for each mode,
    in units of the mean sky line peak; gray dashed lines: +-1 sigma of that mean from the CFrame IVAR."""
    data = {m: (np.load(OUT / f'{label}_{m}_cutouts.npz'), Table.read(OUT / f'{label}_{m}_block_qa.csv')) for m in modes}
    fig, axes = plt.subplots(len(modes), len(LINES), figsize=(2.6 * len(LINES), 3.2 * len(modes)), sharex='col',
                             sharey='col', constrained_layout=True, squeeze=False)
    sp_colors = {1: 'tab:blue', 2: 'tab:green', 3: 'tab:red'}
    for row, m in enumerate(modes):
        c, qa = data[m]
        win = _windows(c)
        sci = c['telescope'] == 'Sci'
        for col, line in enumerate(LINES):
            v, ax = win[line], axes[row, col]
            dw = v['w'] - v['centre']
            ax.plot(dw, 0.15 * np.nanmean(v['sky'][sci], 0) / np.nanmax(np.nanmean(v['sky'][sci], 0)), color='0.75',
                    lw=0.8, label='sky line (x0.15)' if col == 0 else None)
            for sp, color in sp_colors.items():
                sel = sci & (c['spectrograph'] == sp)
                peak = np.nanmax(np.nanmean(v['sky'][sel], 0))
                mean = np.nanmean(v['r'][sel], 0) / peak
                err = np.sqrt(np.nansum(v['err'][sel] ** 2, 0)) / np.sum(np.isfinite(v['r'][sel]), 0) / peak
                ax.plot(dw, mean, color=color, lw=1.0, drawstyle='steps-mid', label=f'SP{sp}' if col == 0 else None)
                ax.plot(dw, err, color='0.5', ls='--', lw=0.6)
                ax.plot(dw, -err, color='0.5', ls='--', lw=0.6)
            ax.axhline(0, color='k', lw=0.4)
            ax.axvspan(-CORE, CORE, color='0.93', zorder=0)
            channel = 'B' if line < 5800 else ('R' if line < 7570 else 'Z')
            if channel == 'B':
                lsf = 'B: survey LSF (not block)'
            else:
                ad = [bool(str(a) == 'True') for a, ch in zip(qa['adopted'], qa['channel']) if ch == channel]
                lsf = f'{channel}: block {sum(ad)}/3' + ('' if all(ad) else ', rest fallback')
            ax.set_title(f'{line:.1f} A\n{m}; {lsf}', fontsize=8)
            if row == len(modes) - 1:
                ax.set_xlabel('wavelength - line [A]')
            if col == 0:
                ax.set_ylabel('mean Science residual / sky peak')
    axes[0, 0].legend(fontsize=7, loc='lower left')
    fig.suptitle(f'Exposure {label}: Science fibers, observed - rendered sky around sky lines (baseline from '
                 f'|dlambda| > {WING:.0f} A removed); shaded: line core +-{CORE:.0f} A')
    fig.savefig(FIG / f'{label}_line_residual_profiles.png', dpi=110)
    plt.close(fig)


def residual_fibers(label, modes=('production', 'new')):
    """Per Science fiber: mean over R lines and over Z lines of the absolute core residual fraction, both modes."""
    tables = {m: residual_metrics(label, m) for m in modes}
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.2), sharey=True, constrained_layout=True)
    groups = {'R': [x for x in LINES if 5800 < x < 7570], 'Z': [x for x in LINES if x >= 7570]}
    summary = []
    for col, (ch, lines) in enumerate(groups.items()):
        ax = axes[col]
        for m, color in zip(modes, ('tab:gray', 'tab:red')):
            t = tables[m]
            t = t[(t['telescope'] == 'Sci') & np.isin(t['line'], lines)]
            fid = np.unique(t['fiberid'])
            value = np.array([np.median(t['abs_fraction'][t['fiberid'] == f]) for f in fid])
            ax.plot(fid, 100 * value, '.', ms=2, color=color, label=f'{m}: median {100 * np.median(value):.2f}%')
            summary.append(dict(exposure=label, mode=m, channel=ch, lines=' '.join(f'{x:.1f}' for x in lines),
                                median_abs_fraction=float(np.median(value)), p90_abs_fraction=float(np.percentile(value, 90)),
                                median_signed_fraction=float(np.median(t['signed_fraction'])),
                                median_core_chi2=float(np.median(t['chi2_per_pixel']))))
        for boundary in (648.5, 1296.5):
            ax.axvline(boundary, color='k', lw=0.5, ls=':')
        ax.set_yscale('log')
        ax.set_xlabel('fiberid (slit position)')
        ax.set_title(f'{ch} lines {", ".join(f"{x:.0f}" for x in lines)} A', fontsize=9)
        ax.legend(fontsize=8)
    axes[0].set_ylabel('sum |residual| / sum sky over core +-3 A [%]\n(median over the lines)')
    fig.suptitle(f'Exposure {label}: Science fibers, absolute sky-line residual in the core (CFrame data; source '
                 'emission included)')
    fig.savefig(FIG / f'{label}_line_residual_fibers.png', dpi=110)
    plt.close(fig)
    return Table(rows=summary)


if __name__ == '__main__':
    FIG.mkdir(exist_ok=True)
    if sys.argv[1] == 'residuals':
        from astropy.table import vstack
        print(statistics(sys.argv[2:]))
        out = vstack([residual_fibers(label) for label in sys.argv[2:]])
        for label in sys.argv[2:]:
            residual_profiles(label)
        out.write(OUT / 'line_residual_summary.csv', overwrite=True)
        print(out)
        sys.exit()
    for item in sys.argv[1:]:
        label, mode = item.split(':')
        maps(label, mode)
        fibers(label, mode)
        examples(label, mode)
        print(item, 'done', flush=True)
