"""Hydrogen-column model of the geocoronal H-alpha line, for the far-sky comparison in geocoronal_model.ipynb.

The emission is the integral of a power-law hydrogen density along the sunlit part of the sightline (outside a cylindrical
Lyman-beta shadow), plus a diffuse term that decays with shadow height. Optional transport terms add the oxygen screening of
the solar beam, first-order tropospheric in-scattering and the Lyman-beta cascade. The log amplitude and the log density
scale are linear in design matrices (local time, season, F10.7); every field has its own constant background.
"""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.special import exprel, ndtr, roots_legendre

import geocoronal_context_model as context

R_EARTH_MM = 6.371
SITE_MM = R_EARTH_MM + context.LCO_HEIGHT_M / 1e6
SHADOW_MM = R_EARTH_MM + .102


def unit_vector(altitude, azimuth):
    alt, az = np.deg2rad(altitude), np.deg2rad(azimuth)
    return np.column_stack((np.cos(alt) * np.sin(az), np.cos(alt) * np.cos(az), np.sin(alt)))


class Rays:
    """Direct illumination beyond the cylindrical Lyβ shadow and a shared diffuse term."""

    def __init__(self, sun_alt, sun_az, target_alt, target_az, *, o2_screen=False):
        s = unit_vector(sun_alt, sun_az)
        u = unit_vector(target_alt, target_az)
        observer = np.array([0., 0., SITE_MM])
        s_u = np.einsum("ij,ij->i", s, u)
        perp = u - s_u[:, None] * s
        origin = observer - (s @ observer)[:, None] * s
        a = np.einsum("ij,ij->i", perp, perp)
        b = np.einsum("ij,ij->i", origin, perp)
        c = np.einsum("ij,ij->i", origin, origin) - SHADOW_MM**2
        root = np.sqrt(np.maximum(0, b*b-a*c))
        distance = np.full_like(a, np.inf)
        np.divide(-c, b+root, out=distance, where=(a > 0) & (b >= 0))
        np.divide(root-b, a, out=distance, where=(a > 0) & (b < 0))
        distance = np.where(c < 0, distance, 0.)
        impact_sq = SITE_MM**2 * (1-u[:, 2]**2)
        boundary = np.hypot(distance + SITE_MM*u[:, 2], np.sqrt(impact_sq))
        self.height = boundary - R_EARTH_MM
        x, weights = roots_legendre(48)
        x = (x + 1.) / 2.
        # Transform the semi-infinite radial integral to a finite interval.
        radial = boundary[:, None] + 2*x/(1-x)
        self.altitude = radial - R_EARTH_MM
        self.weights = weights/(1-x)**2 / np.sqrt(1-impact_sq[:, None]/radial**2)
        self.diffuse = np.exp(-self.height/10.)
        if o2_screen:
            self._screen_nodes(s, u, observer, a, b, c, distance)

    def _screen_nodes(self, s, u, observer, a, b, c, distance):
        # Subtract the absorbed part of the direct column between the black
        # level and the radius where tangent oxygen opacity is negligible.
        outer_c = c + SHADOW_MM**2 - (R_EARTH_MM + .32)**2
        root = np.sqrt(np.maximum(0, b*b-a*outer_c))
        end = np.zeros_like(a)
        np.divide(-outer_c, b+root, out=end, where=(a > 0) & (b >= 0))
        np.divide(root-b, a, out=end, where=(a > 0) & (b < 0))
        start = np.where(np.isfinite(distance), distance, 0.)
        span = np.maximum(end-start, 0.)
        x, w = roots_legendre(32)
        t = start[:, None] + span[:, None]*(x+1)/2
        points = observer + t[:, :, None]*u[:, None, :]
        sunward = np.einsum("ijk,ik->ij", points, s)
        tangent = np.linalg.norm(points - sunward[:, :, None]*s[:, None, :], axis=2)
        altitude = np.linalg.norm(points, axis=2) - R_EARTH_MM
        # Exponential O₂ with vertical optical depth one at 135 km. The
        # Gaussian tangent approximation integrates only the path toward the Sun.
        h_o2 = .010
        impact = np.maximum(tangent, R_EARTH_MM)
        tau = np.exp((R_EARTH_MM + .135 - impact)/h_o2)
        tau *= np.sqrt(2*np.pi*impact/h_o2) * ndtr(-sunward/np.sqrt(impact*h_o2))
        lost = -np.expm1(-tau)
        self.altitude = np.column_stack((self.altitude, altitude))
        self.weights = np.column_stack((self.weights, -span[:, None]*w*lost/2))

    @classmethod
    def from_frame(cls, d, *, o2_screen=False):
        return cls(d.sun_alt_calc, d.sun_az, d.tgt_alt, d.tgt_az, o2_screen=o2_screen)

    def direct(self, scale):
        # The power-law density is an empirical proxy for the neutral H profile.
        return np.sum((1 + self.altitude/scale)**-3 * self.weights, axis=1)


def cascade_fraction(height_km, after_midnight):
    """Share of the H-alpha produced through Lyman-beta: WHAM Balmer ratio from Gardner et al. (2017), Table 3, equation 2."""
    a = np.array([[5.24, -.00262, 7.03, -.000492, 1.41],
                  [6.15, -.00216, 7.60, -.000499, 1.34]])
    b = np.array([[.194, -.000198, .841, -.000813, .06],
                  [.602, -.000402, .872, -.00141, .06]])
    h = np.clip(np.asarray(height_km, dtype=float), 200., 8000.)
    side = np.asarray(after_midnight, dtype=int)

    def brightness(coeff):
        v, slope_v, w, slope_w, floor = coeff[side].T
        return v*np.exp(slope_v*h) + w*np.exp(slope_w*h) + floor

    return .52*brightness(b)/brightness(a)


def scattered_sky(frame, *, o2_screen, n_mu=7, n_az=16):
    """First-order tropospheric in-scattering in the extinction-corrected flux convention."""
    mu, weights = roots_legendre(n_mu)
    mu, weights = (mu+1)/2, weights/2
    mu_grid, az_grid = np.meshgrid(mu, np.arange(n_az)*360./n_az)
    alt = np.rad2deg(np.arcsin(mu_grid.ravel()))
    az = az_grid.ravel()
    directions = unit_vector(alt, az)
    # Read the same site extinction curve as the far-arm line measurements.
    extinction = np.genfromtxt(context.GEO_DIR/"lco_extinction.txt")
    tau = np.log(10)*.4*np.interp(6562.8, extinction[:, 0], extinction[:, 1])
    target = unit_vector(frame.tgt_alt, frame.tgt_az)
    result = np.empty(len(frame))
    for i in range(0, len(frame), 256):
        section = slice(i, min(i+256, len(frame)))
        solar = frame.iloc[section]
        n = len(solar)
        rays = Rays(np.repeat(solar.sun_alt_calc, len(alt)), np.repeat(solar.sun_az, len(alt)),
                    np.tile(alt, n), np.tile(az, n), o2_screen=o2_screen)
        sky = (9.3*rays.direct(2.3) + rays.diffuse).reshape(n, -1)
        cos_scatter = target[section] @ directions.T
        phase = 3/(16*np.pi)*(1+cos_scatter**2)
        inv_mu_out = 1/target[section, 2, None]
        path = tau*inv_mu_out*exprel(tau*(inv_mu_out - 1/mu_grid.ravel()))
        result[section] = (sky*phase*path) @ np.tile(weights*2*np.pi/n_az, n_az)
    return result


def leave_field_out(d, geo, background):
    """Same-night correction of the geocoronal part from the other fields of the half-night; returns total flux and the
    number of other fields."""
    prediction = geo.copy()
    counts = np.zeros(len(d), dtype=int)
    time = d.jd.to_numpy() * 24
    field = d.field.to_numpy()
    flux, error = d.R.to_numpy(), d.R_err.to_numpy()
    for rows in d.groupby("hn").indices.values():
        for i in rows:
            other = rows[field[rows] != field[i]]
            counts[i] = len(other)
            if other.size:
                prediction[i] = context.same_night_correction(
                    time[i], geo[i], time[other], geo[other], background[other],
                    flux[other], error[other], sig_k=.2, sig_a=.4, tau_h=1.,
                )[0]
    return prediction + background, counts


def zscore(x):
    x = np.asarray(x, float)
    return (x - np.nanmean(x)) / np.nanstd(x)


def ap_lagged(far, lag=1):
    """Daily Ap of the UT day `lag` days before each exposure (GFZ file), as log(1 + Ap)."""
    rows = [[float(v) for v in line.split()[:28]] for line in open(context.GFZ_DAILY) if not line.startswith("#") and line.strip()]
    g = np.array(rows)
    day = context._day_number(pd.to_datetime(dict(year=g[:, 0].astype(int), month=g[:, 1].astype(int), day=g[:, 2].astype(int))))
    ap = pd.Series(np.where(g[:, 23] >= 0, g[:, 23], np.nan)).interpolate().bfill().ffill().values
    value, _ = context._lagged(day, np.log1p(ap), np.floor(far.jd.to_numpy() - 2440587.5).astype(int), lag, None)
    return value


def local_time_season(far):
    """Features of the variable-amplitude model: local time, season and their product."""
    time = far.t_mid.to_numpy() / 4
    season = far[["doy_sin", "doy_cos"]].to_numpy()
    return np.column_stack((time, season, time[:, None] * season))


def best_design(far, *, f107_stats=None):
    """Design matrices of the adopted model: the log amplitude depends on local time, season and F10.7; the log density scale on
    F10.7, local time and season (previous-day and trailing 81-day F10.7, standardized)."""
    time = far.t_mid.to_numpy() / 4
    season = far[["doy_sin", "doy_cos"]].to_numpy()
    values = far[["f107_lag1", "f107_t81"]].to_numpy()
    if f107_stats is None:
        f107 = np.column_stack((zscore(values[:, 0]), zscore(values[:, 1])))
    else:
        center, scale = f107_stats
        f107 = (values - center) / scale
    return np.column_stack((local_time_season(far), f107)), np.column_stack((f107, time, season))


def column_fit(far, rays, x_amp, x_scale, *, scatter=None, cascade=None, solar_column="eve_interp", fit_all=False):
    """Fit the hydrogen column in night-grouped folds (`far.fold`), the log amplitude and the log density scale linear in
    x_amp and x_scale. `scatter` (tropospheric in-scattering, with a fitted albedo) and `cascade` (Lyman-beta cascade
    fraction) are optional. Returns the same-night total-flux prediction, the geocoronal part, the background and the
    per-fold parameters. Set fit_all to fit a single set of parameters on all rows."""
    field_design = pd.get_dummies(far.field, dtype=float).to_numpy()
    n_a, n_s, n_f = x_amp.shape[1], x_scale.shape[1], field_design.shape[1]
    n_head = 4 + n_a + n_s
    h_alpha = np.ones(len(far)) if cascade is None else 1 / (1 - cascade)
    scattered = np.zeros(len(far)) if scatter is None else scatter / 9.3
    free = np.ones(n_head + n_f, dtype=bool)
    free[3] = scatter is not None                                              # the albedo exists only with in-scattering
    geo, bg = np.empty(len(far)), np.empty(len(far))
    out = []
    flux, err = far.R.to_numpy(), np.hypot(far.R_err.to_numpy(), .25)
    if fit_all:
        rows = np.arange(len(far))
        splits = [(0, rows, rows)]
    else:
        folds = far.fold.to_numpy()
        splits = [(fold, np.flatnonzero(folds != fold), np.flatnonzero(folds == fold)) for fold in np.unique(folds)]
    for fold, train, test in splits:
        solar = np.log(10) * (far[solar_column].to_numpy() - far[solar_column].iloc[train].median())

        def evaluate(p, rows, derivatives=False):
            log_norm, log_scale, gamma, albedo = p[:4]
            norm = np.exp(log_norm + x_amp[rows] @ p[4:4 + n_a])
            scale = np.exp(log_scale + x_scale[rows] @ p[4 + n_a:n_head])
            ratio = rays.altitude[rows] / scale[:, None]
            kernel = (1 + ratio)**-3 * rays.weights[rows]
            direct = norm * kernel.sum(axis=1)
            in_scattered = norm * scattered[rows]
            sun = np.exp(gamma * solar[rows])
            emission = sun * ((direct + rays.diffuse[rows]) * h_alpha[rows] + albedo * in_scattered)
            if derivatives:
                dn = sun * (direct * h_alpha[rows] + albedo * in_scattered)
                dr = sun * h_alpha[rows] * norm * (3 * kernel * ratio / (1 + ratio)).sum(axis=1)
                return np.column_stack((dn, dr, emission * solar[rows], sun * in_scattered,
                                        dn[:, None] * x_amp[rows], dr[:, None] * x_scale[rows], field_design[rows]))
            return emission, field_design[rows] @ p[n_head:]

        lo = np.r_[np.log([.01, .1]), 0., 0., np.full(n_a + n_s, -1.5), np.full(n_f, -4.)]
        hi = np.r_[np.log([200., 30.]), 3., 1., np.full(n_a + n_s, 1.5), np.full(n_f, 15.)]
        start = np.r_[np.log([10., 2.]), .5, .5 if scatter is not None else 0., np.zeros(n_a + n_s), np.full(n_f, 2.)]

        def expand(q):
            p = start.copy()
            p[free] = q
            return p

        fit = least_squares(lambda q: (sum(evaluate(expand(q), train)) - flux[train]) / err[train], start[free],
                            jac=lambda q: evaluate(expand(q), train, True)[:, free] / err[train, None],
                            bounds=(lo[free], hi[free]), loss="soft_l1", max_nfev=110)
        if not fit.success:
            raise RuntimeError(fit.message)
        p = expand(fit.x)
        geo[test], bg[test] = evaluate(p, test)
        out.append(dict(fold=fold, log_norm=p[0], log_scale=p[1], gamma=p[2], albedo=p[3],
                        **{f"amp_{i}": v for i, v in enumerate(p[4:4 + n_a])}, **{f"scale_{i}": v for i, v in enumerate(p[4 + n_a:n_head])}))
    total = geo + bg if fit_all else leave_field_out(far, geo, bg)[0]
    return total, geo, bg, pd.DataFrame(out)
