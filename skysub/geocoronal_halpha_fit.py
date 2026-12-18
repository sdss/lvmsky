"""Halpha emission fit for LVM sky spectra with a fixed solar (Fraunhofer) absorption profile.

The sky continuum near Halpha is partly scattered sunlight (zodiacal light, moonlight, starlight), which carries the
solar Halpha absorption line.  That absorption sits exactly under the geocoronal emission, so the emission flux depends
on how much of the continuum is solar-like.  Fitting the solar fraction `s` together with the emission is degenerate,
so `s` is *not* fit per spectrum:

* s = Q * (1 - C0 / cont), where `cont` is the sky continuum near 6600 A.  C0 is a non-solar pseudo-continuum
  (airglow) and Q the effective depth of the Halpha line relative to the other Fraunhofer lines.  C0 and the shape
  were calibrated on the pooled chi2 of the Halpha core over ~11,000 spectra of all Moon states.  Q is set by requiring
  that Moon-up fluxes show no trend with continuum level against a geocoronal model trained on Moon-down rows (the
  geocoronal emission cannot depend on the Moon).  This is done on the even nights only; the odd nights test it (see
  the notebook, "Calibration of Q on separate nights").  Result: Q = 0.964 +- 0.008.
* The wavelength offset of the template (about +0.27 A, a wavelength-scale offset between the tabulated solar spectrum
  and the LVM sky frames) is fit per spectrum from the Fraunhofer lines in +-45 A when the continuum is bright enough
  (> 150 units); otherwise the global value is used.
"""
import numpy as np
from scipy.optimize import curve_fit, least_squares
from pathlib import Path

HA = 6562.80
OH_LINES = (6553.6, 6568.8, 6577.4)
SOLAR_FILE = Path(__file__).resolve().parent / "sky_decomp" / "data" / "Spectre_HR_LATMOS_Meftah_V1_350_1000nm.txt"
Q, C0, SHIFT0, S_ERR = 0.964, 11.6, 0.27, 0.02
SHIFT_ERR0 = 0.09                                   # A, scatter of the fitted template shift; its error when the shift is not fit per row
WIDE_HALF = 47.0                                    # cut-out half-width needed (A)

_sol = np.loadtxt(SOLAR_FILE, comments=";")
_sol = _sol[(_sol[:, 0] > 645) & (_sol[:, 0] < 667)]
_lv = _sol[:, 0] * 10.0
_s2 = (1e4 / _lv) ** 2
_la = _lv / (1 + 8.34254e-5 + 2.406147e-2 / (130 - _s2) + 1.5998e-4 / (38.9 - _s2))    # vacuum -> air
_grid = np.arange(HA - 60, HA + 60, 0.01)
_hi = np.interp(_grid, _la, _sol[:, 1] / np.percentile(_sol[np.abs(_la - HA) < 40, 1], 95))
_cache = {}


def solar_template(sig):
    """Continuum-normalized solar spectrum convolved with a Gaussian LSF of sigma `sig` [A]; returns f(wavelength)."""
    k = float(np.round(np.clip(sig, 0.40, 1.0), 2))
    if k not in _cache:
        hw = int(5 * k / 0.01)
        ker = np.exp(-0.5 * (np.arange(-hw, hw + 1) * 0.01 / k) ** 2); ker /= ker.sum()
        _cache[k] = np.convolve(np.pad(_hi, hw, mode="edge"), ker, mode="valid")
    c = _cache[k]
    return lambda xx: np.interp(xx, _grid, c)


def solar_shift(w, f, sig, half=45.0, mask_ha=3.5, mask_oh=2.5, npoly=3):
    """Template shift [A] and its error from the Fraunhofer lines away from Halpha and the OH lines (continuum x template)."""
    m = np.abs(w - HA) <= half
    x, y = w[m], f[m]
    keep = np.isfinite(y) & (np.abs(x - HA) > mask_ha)
    for l in OH_LINES:
        keep &= np.abs(x - l) > mask_oh
    x, y = x[keep], y[keep]
    if len(x) < 40:
        return None
    tpl = solar_template(sig); xs = (x - HA) / half; base = np.median(y)
    noise = 1.4826 * np.median(np.abs(y - np.median(y))) + 1e-12
    res = lambda p: y - np.polynomial.polynomial.polyval(xs, p[:npoly]) * (1 + p[npoly] * (tpl(x - p[npoly + 1]) - 1))
    best = None
    for s0 in (0.1, 0.9):
        try:
            r = least_squares(res, np.r_[base, np.zeros(npoly - 1), s0, 0.0],
                              bounds=(np.r_[-np.inf * np.ones(npoly), 0.0, -1.5], np.r_[np.inf * np.ones(npoly), 1.0, 1.5]),
                              loss="soft_l1", f_scale=noise, x_scale=np.r_[np.abs(base) * np.ones(npoly) + 1e-9, 0.1, 0.1])
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        return None
    rr = best.fun; sc = 1.4826 * np.median(np.abs(rr - np.median(rr)))
    try:
        cov = np.linalg.inv(best.jac.T @ best.jac) * sc ** 2
    except np.linalg.LinAlgError:
        return None
    return best.x[npoly + 1], float(np.sqrt(abs(cov[npoly + 1, npoly + 1])))


def solar_fraction(cont, q=None):
    return float(np.clip((Q if q is None else q) * (1.0 - C0 / max(cont, C0)), 0.0, 1.0))


def _model(x, c0, c1, amp, mu, sig, a1, a2, a3, dl, sig_oh, s, shift, tpl):
    y = (c0 + c1 * (x - HA)) * (1 + s * (tpl(x - shift) - 1)) + amp * np.exp(-0.5 * ((x - mu) / sig) ** 2)
    for a, l0 in zip((a1, a2, a3), OH_LINES):
        y = y + a * np.exp(-0.5 * ((x - l0 - dl) / sig_oh) ** 2)
    return y


def fit_spectrum(w, f, lsf_fwhm, half_window=17.0, dv_max=100.0, force_shift_fit=True, q=None):
    """Fit Halpha (+ three OH lines, linear continuum, fixed solar absorption) in one spectrum.

    `w`, `f` must cover +-WIDE_HALF around Halpha; f in 1e-16 erg s-1 cm-2 A-1.  Returns a dict; flux in 1e-16 erg s-1 cm-2."""
    out = dict(flux=np.nan, flux_err=np.nan, amp=np.nan, mu=np.nan, sigma=np.nan, cont=np.nan, slope=np.nan, oh1=np.nan,
               oh2=np.nan, oh3=np.nan, oh_dl=np.nan, oh_sigma=np.nan, lsf_sigma=np.nan, solar_frac=np.nan, solar_shift=np.nan,
               cont_ref=np.nan, abs_used=True, snr=np.nan, noise=np.nan, chi2r=np.nan, ok=False)
    if np.isfinite(f).sum() < 0.8 * len(f):
        return out
    cont = float(np.nanmedian(f[np.abs(w - 6600) < 8]))
    sig_lsf = 0.68 if not np.isfinite(lsf_fwhm) else lsf_fwhm / 2.3548
    s, shift, shift_err = solar_fraction(cont, q), SHIFT0, SHIFT_ERR0
    if force_shift_fit and cont > 150:
        r = solar_shift(w, f, sig_lsf)
        if r is not None and r[1] < 0.15:
            shift, shift_err = r[0], max(r[1], 0.01)
    out.update(cont_ref=cont, solar_frac=s, solar_shift=shift, lsf_sigma=sig_lsf)
    sel = np.abs(w - HA) <= half_window
    x, y = w[sel], f[sel]
    g = np.isfinite(y); x, y = x[g], y[g]
    if g.sum() < 0.8 * len(g) or not np.isfinite(f[np.abs(w - 6600) < 8]).any():     # the Halpha window and the continuum window need data of their own
        return out
    tpl = solar_template(sig_lsf)
    base = np.percentile(y, 10); ymax = max(np.ptp(y), 1e-30); dmu = HA * dv_max / 299792.458
    k = lambda l0: np.argmin(np.abs(x - l0)); pk = lambda l0: max(y[max(k(l0) - 1, 0):k(l0) + 2].max() - base, 0)
    srange = (0.8 * sig_lsf, 1.3 * sig_lsf)
    p0 = [base, 0.0, pk(HA), HA, sig_lsf, *[pk(l) for l in OH_LINES], 0.0, sig_lsf]
    lo = [-np.inf, -np.inf, -ymax, HA - dmu, srange[0], 0, 0, 0, -0.5, srange[0]]
    hi = [np.inf, np.inf, 2 * ymax, HA + dmu, srange[1], 2 * ymax, 2 * ymax, 2 * ymax, 0.5, srange[1]]
    eps = 1e-6 * ymax; p0 = np.clip(p0, np.array(lo) + eps, np.array(hi) - eps)
    fm = lambda xx, *p: _model(xx, *p, s, shift, tpl)
    noise = 1.4826 * np.median(np.abs(y - np.median(y))) / 3.0 or 1.0
    try:
        for _ in range(2):
            popt, pcov = curve_fit(fm, x, y, p0=p0, bounds=(lo, hi), sigma=np.full_like(x, noise), absolute_sigma=True, maxfev=6000)
            r = y - fm(x, *popt); noise = 1.4826 * np.median(np.abs(r - np.median(r))); p0 = popt
    except (RuntimeError, ValueError):
        return out
    amp, sig = popt[2], popt[4]; F = amp * sig * np.sqrt(2 * np.pi)
    J = np.zeros(len(popt)); J[2] = sig * np.sqrt(2 * np.pi); J[4] = amp * np.sqrt(2 * np.pi)
    Ferr = np.sqrt(J @ pcov @ J)
    for s2, sh2 in ((min(s + S_ERR, 1.5), shift), (s, shift + shift_err)):
        # uncertainty of the solar fraction (row-to-row scatter of the calibration) and of the template shift, each propagated by a refit
        try:
            pp = curve_fit(lambda xx, *p: _model(xx, *p, s2, sh2, tpl), x, y, p0=popt, bounds=(lo, hi),
                           sigma=np.full_like(x, noise), absolute_sigma=True, maxfev=6000)[0]
            Ferr = np.hypot(Ferr, abs(pp[2] * pp[4] * np.sqrt(2 * np.pi) - F))
        except Exception:
            pass
    out.update(flux=F, flux_err=Ferr, amp=amp, mu=popt[3], sigma=sig, cont=popt[0], slope=popt[1], oh1=popt[5], oh2=popt[6],
               oh3=popt[7], oh_dl=popt[8], oh_sigma=popt[9], noise=noise, snr=F / Ferr if Ferr > 0 else np.nan,
               chi2r=np.sum((r / noise) ** 2) / (len(x) - len(popt)), ok=bool(np.isfinite(Ferr) and Ferr > 0))
    return out
