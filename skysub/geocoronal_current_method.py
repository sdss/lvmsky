"""The geocoronal Halpha method currently in use, applied to the collated sky spectra of the median stack.

This is a reimplementation of the fitting and the model of `geocoronal_lib_claude.py` (which reads individual exposures) so that it
can be scored against the same rows as `geocoronal_context_model.py`.  Everything that matters for the comparison is kept:

Measurement (`measure_current`)
  * one Gaussian plus a constant on 6559-6566 A, free width, no solar absorption and no OH lines;
  * starting values: amplitude = window maximum, center 6562.79 A, sigma 0.65 A;
  * the spectrum is skipped when its 6530-6600 A median is outside the allowed range, when the 6530-6540 A median is
    negative, or when the summed flux in 6561-6565 A does not exceed the 6530-6600 A median (no emission);
  * the flux error is the amplitude error times sigma sqrt(2 pi) (the width is not propagated).  The stack carries no inverse
    variance, so the pixel noise comes from the pixel-to-pixel scatter of the 6530-6600 A window.

Model (`CurrentModel`)
  * global: R = r0 exp(-h/tau) + rbgr on Moon-down rows;
  * per half-night: one tau for each half of the night (profiled over tau), r0 and rbgr for every night and half, solved
    analytically; nights with rbgr < 0.1 R get the section median rbgr and r0 is refit;
  * prediction for a night: its own table entry if it exists, otherwise the medians of the tables of the nights within
    +-2, +-5, +-50, otherwise the global fit; above 15,000 km or above 20 R the global fit.  The background `rbgr` is one value
    per night (not per field) and is part of the prediction.

Nights are keyed by `night = floor(JD)` of the observation time and the halves split at 16.5 h UT, as in the context model; the
original keyed nights on the survey date.  All fluxes are Rayleighs; baselines are in 1e-16 erg s-1 cm-2 A-1 (the original cuts
1e-15 < baseline < 7e-15 erg s-1 cm-2 A-1 are 10 < baseline < 70 here).
"""
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit, least_squares, minimize_scalar

HA_CUR = 6562.79
BASE_RANGE = (10.0, 70.0)          # baseline range of the model fits [1e-16 erg s-1 cm-2 A-1]
BASE_MAX_MEASURE = 400.0           # a spectrum brighter than this is not fit
ERR_MAX = 0.4                      # R
H_MAX_KM = 15000.0
R0_MAX = 50.0


def _gauss_const(x, a, m, s, c):
    return a * np.exp(-0.5 * ((x - m) / s) ** 2) + c


def measure_current(wave, flux2d):
    """Fit every row.  `flux2d` is in 1e-16 erg s-1 cm-2 A-1 and covers at least 6530-6600 A.
    Returns a DataFrame with the line flux [1e-16 erg s-1 cm-2] and its error, the 6530-6600 A baseline and the fit parameters."""
    sub = (wave > 6530) & (wave < 6600)
    win = (wave > 6559) & (wave < 6566)
    ha = (wave > 6561) & (wave < 6565)
    lo = (wave > 6530) & (wave < 6540)
    rows = []
    for f in np.asarray(flux2d, dtype=float):
        out = dict(c_flux=np.nan, c_flux_err=np.nan, c_baseline=np.nan, c_mean=np.nan, c_sigma=np.nan, c_ok=False)
        fs = f[sub]
        if not np.isfinite(fs).all() or not np.isfinite(f[win]).all():
            rows.append(out); continue
        base = np.median(fs)
        out["c_baseline"] = base
        if base < 0 or base > BASE_MAX_MEASURE or np.median(f[lo]) < 0:
            rows.append(out); continue
        if not (np.sum(f[ha]) > base * ha.sum() and base > 0):
            rows.append(out); continue
        noise = 1.4826 * np.median(np.abs(np.diff(fs) - np.median(np.diff(fs)))) / np.sqrt(2) + 1e-12
        x, y = wave[win], f[win]
        try:
            p, cov = curve_fit(_gauss_const, x, y, p0=[y.max(), HA_CUR, 0.65, 0.0], sigma=np.full_like(x, noise), absolute_sigma=True, maxfev=4000)
        except (RuntimeError, ValueError):
            rows.append(out); continue
        s = abs(p[2])
        out.update(c_flux=p[0] * s * np.sqrt(2 * np.pi), c_flux_err=np.sqrt(abs(cov[0, 0])) * s * np.sqrt(2 * np.pi),
                   c_mean=p[1], c_sigma=s, c_ok=bool(np.isfinite(cov[0, 0])))
        rows.append(out)
    return pd.DataFrame(rows)


def _wls(A, w, y):
    """Weighted least squares for y = r0 A + rbgr; returns (r0, rbgr) or None."""
    wAA, wA1, w11, wAy, w1y = w @ (A * A), w @ A, w.sum(), w @ (A * y), w @ y
    det = wAA * w11 - wA1 * wA1
    if det <= 0:
        return None
    return (wAy * w11 - w1y * wA1) / det, (wAA * w1y - wA1 * wAy) / det


def _glob(p, h):
    return p[1] * np.exp(-(h / 1e3) / p[0]) + p[2]


class CurrentModel:
    """Fit the global model and the per-half-night tables on a frame with columns
    night, half (0 = first half of the night, 1 = second), h_km, R, R_err, moon_alt, moon_fli, baseline (1e-16 units)."""

    def fit(self, d):
        d = d.reset_index(drop=True)
        g = d[(d.moon_alt < 0) & d.baseline.between(1e-15 / 1e-16, 7e-15 / 1e-16) & (d.R_err < ERR_MAX)]
        self.glob = least_squares(lambda p: (_glob(p, g.h_km.values) - g.R.values) / g.R_err.values, [3.0, 5.0, 2.0]).x
        self.tables = [{}, {}]
        for sec in (0, 1):
            q = d[(d.moon_fli < 0.2) & d.baseline.between(*BASE_RANGE) & (d.R_err < ERR_MAX) & (d.half == sec) & (d.h_km < H_MAX_KM)]
            cnt = q.groupby("night").size()
            q = q[q.night.isin(cnt.index[cnt > 5])]
            if q.empty:
                continue
            x, y, w, nt = q.h_km.values / 1e3, q.R.values, 1.0 / q.R_err.values ** 2, q.night.values
            groups = [np.flatnonzero(nt == n) for n in np.unique(nt)]

            def chi2(tau):
                A = np.exp(-x / tau); tot = 0.0
                for ix in groups:
                    r = _wls(A[ix], w[ix], y[ix])
                    if r is None:
                        tot += 1e10; continue
                    tot += np.sum(w[ix] * (r[0] * A[ix] + r[1] - y[ix]) ** 2)
                return tot
            tau = minimize_scalar(chi2, bounds=(0.5, 20.0), method="bounded", options={"xatol": 1e-3}).x
            A = np.exp(-x / tau)
            for n, ix in zip(np.unique(nt), groups):
                r = _wls(A[ix], w[ix], y[ix])
                if r is None:
                    continue
                r0, rb = max(r[0], 0.0), max(r[1], 0.0)
                if r0 < R0_MAX:
                    self.tables[sec][n] = dict(tau=tau, r0=r0, rbgr=rb)
        self._fix_poor_background(d)
        return self

    def _fix_poor_background(self, d):
        for sec in (0, 1):
            good = [v["rbgr"] for v in self.tables[sec].values() if v["rbgr"] > 0.1]
            med = float(np.median(good)) if good else 2.0
            for n, v in self.tables[sec].items():
                if v["rbgr"] < 0.1:
                    v["rbgr"] = med
                    q = d[(d.moon_alt < 0) & (d.baseline > 10.0) & (d.R_err < ERR_MAX) & (d.half == sec) & (d.h_km < H_MAX_KM) & (d.night == n)]
                    if len(q):
                        A = np.exp(-(q.h_km.values / 1e3) / v["tau"]); w = 1.0 / q.R_err.values ** 2
                        den = w @ (A * A)
                        v["r0"] = max(w @ (A * (q.R.values - med)) / den, 0.0) if den > 0 else 0.0

    def _entry(self, sec, night, neighbors_only):
        tab = self.tables[sec]
        if not neighbors_only and night in tab:
            return tab[night], 3
        for half_width in (2, 5, 50):
            hit = [tab[night + i] for i in range(-half_width, half_width + 1) if (night + i) in tab and not (neighbors_only and i == 0)]
            if hit:
                return {k: float(np.median([v[k] for v in hit])) for k in ("tau", "r0", "rbgr")}, 2
        return None, 1

    def predict(self, d, mode="neighbors"):
        """Prediction (and quality flag 1 global / 2 neighboring nights / 3 own night) for every row.
        mode 'neighbors': the night's own table entry is ignored; 'night': it is used, and with `loo` the row itself is left out of it."""
        out, flag = np.zeros(len(d)), np.zeros(len(d), int)
        for i, (n, sec, h) in enumerate(zip(d.night.values, d.half.values, d.h_km.values)):
            e, f = (None, 1) if h > H_MAX_KM else self._entry(int(sec), int(n), mode == "neighbors")
            v = _glob(self.glob, h) if e is None else e["r0"] * np.exp(-(h / 1e3) / e["tau"]) + e["rbgr"]
            if e is not None and v > 20:
                v, f = _glob(self.glob, h), 1
            out[i], flag[i] = v, f
        return out, flag

    def predict_night_loo(self, d, exclude_field=True):
        """Prediction for a target from the other data of its own night, which is how a science pointing is predicted.

        The night's `r0` and `rbgr` are refit analytically (tau stays at the section value) from the usable rows of the half-night
        with the same cuts and the same rbgr rule as the tables, leaving out the target row and, with `exclude_field` (needs a
        `field` column), every row of the target's own sky field.  A science pointing is never in a sky field, so this is the case
        that matters.  With fewer than 3 rows left, or when the night has no table entry, the neighbor-night prediction is used."""
        d = d.reset_index(drop=True)
        out, flag = self.predict(d, "neighbors")
        use = ((d.moon_fli < 0.2) & d.baseline.between(*BASE_RANGE) & (d.R_err < ERR_MAX) & (d.h_km < H_MAX_KM)).values
        med = [np.median([v["rbgr"] for v in self.tables[s_].values() if v["rbgr"] > 0.1] or [2.0]) for s_ in (0, 1)]
        fld = d.field.values if exclude_field else np.zeros(len(d), int)
        for (n, sec), ix in d.groupby(["night", "half"]).indices.items():
            tab = self.tables[int(sec)].get(n)
            if tab is None:
                continue
            ok = ix[use[ix]]
            x, y, w = d.h_km.values[ok] / 1e3, d.R.values[ok], 1.0 / d.R_err.values[ok] ** 2
            A = np.exp(-x / tab["tau"])
            for i in ix:
                if d.h_km.values[i] > H_MAX_KM:
                    continue
                keep = (ok != i) & (fld[ok] != fld[i]) if exclude_field else (ok != i)
                if keep.sum() < 3:
                    continue
                r = _wls(A[keep], w[keep], y[keep])
                if r is None:
                    continue
                r0, rb = max(r[0], 0.0), max(r[1], 0.0)
                if rb < 0.1:
                    rb = med[int(sec)]; den = w[keep] @ (A[keep] ** 2)
                    r0 = max(w[keep] @ (A[keep] * (y[keep] - rb)) / den, 0.0) if den > 0 else 0.0
                v = r0 * np.exp(-(d.h_km.values[i] / 1e3) / tab["tau"]) + rb
                if v <= 20 and r0 < R0_MAX:
                    out[i], flag[i] = v, 3
        return out, flag
