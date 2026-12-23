"""Predict geocoronal Hα at Las Campanas from time and pointing.

From this directory, or with `skysub` on the Python path:

    from geocoronal_semi_empirical import SemiEmpiricalModel, load_night_anchors

    model = SemiEmpiricalModel.load()
    result = model.predict_exposure("2024-03-15T02:30:00", 130.0, -35.0)
    print(result[["G", "in_range", "solar_stale_days"]])

Times are UTC exposure starts (ISO strings, astropy Time, or UTC Julian dates).
RA and Dec are ICRS degrees. Scalar or broadcastable array inputs are accepted.
The default duration is 900 seconds. The model builds context at mid-exposure.
`G` is geocoronal Hα in Rayleighs above the atmosphere. The fitted WHAM field
background is reported separately and is used only for calibration fields.
Out-of-range pointings receive NaN. Check `in_training_dates` too when using
the fit outside the survey epoch.

To use same-half-night far-sky measurements from the notebook's CSV:

    night = model.predict_night(
        obstime="2024-03-08T09:14:48.722", ra=201.941410, dec=-43.020030,
    )
    print(night[["G_context", "G_night", "n_anchors"]])

The default CSV is beside this module. Pass `anchors_csv` for a different
file. To inspect or reuse a night's measurements, call
`load_night_anchors(obstime, csv_path=...)`.
The resulting table can also be passed as the first argument to
`model.predict_night(anchors, obstime, ra, dec)`.

`anchors` has columns `obstime, ra, dec, R, R_err`. Its Hα measurements and
errors are in Rayleighs, corrected at the sky pointing's airmass. An optional
`exptime_s` column gives anchor durations. Only fitted WHAM fields within
one degree of the anchor pointing are used by default. The target's own
WHAM field is excluded. See `G_context`, `G_night`, `scale`, and `n_anchors`.

Fit a new model with `SemiEmpiricalModel.fit(data)` using the prepared far-sky
`data` frame from geocoronal_model.ipynb, or pass a table with `obstime, ra, dec,
R, R_err` and optionally `exptime_s`. Save it with `model.save(path)`.
`cv_predict` uses the same fitting functions for the notebook comparison.

The repository includes the solar tables used for the original fit.
To refresh them for a date interval without replacing the originals:

    from geocoronal_semi_empirical import download_solar_tables

    tables = download_solar_tables("2024-01-01", "2024-03-31", directory="solar")
    result = model.predict_exposure("2024-03-15T02:30:00", 130.0, -35.0,
                                    solar_dir=tables)

The downloader queries GFZ for F10.7 and LASP LISIRD for FISM2 and the daily
SDO/EVE spectrum. It requests the lookback needed for solar averages and
extra days for EVE interpolation. Prediction uses the local tables. Geometry
uses the repository's WHAM catalog and its standard Skyfield ephemeris cache.
"""
from dataclasses import dataclass
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from sklearn.preprocessing import SplineTransformer
from threadpoolctl import threadpool_limits

import geocoronal_physical_model as physical
import geocoronal_context_model as context


DEFAULT_MODEL = Path(__file__).with_name("geocoronal_semi_empirical.json")
DEFAULT_ANCHOR_CSV = Path(__file__).with_name("geocoronal_flux_far_sky.csv")
DEFAULT_SOLAR_DIR = Path.home() / ".cache" / "lvmsky" / "geocoronal_solar"
GFZ_URL = "https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt"
LASP_URL = "https://lasp.colorado.edu/lisird/latis/dap"
SOLAR_PROXIES = ["f107_lag1", "f107_t81", "lyb_lag1", "lyb_27", "eve_interp"]
ANCHOR_COLUMNS = ["obstime", "ra", "dec", "R", "R_err"]
FAR_SKY_TO_R = 1e-16 / (np.pi * (35.3 / 2)**2 * 5.661e-18)


def feature_blocks(d, train=None, *, state=None, return_state=False):
    fitting = state is None
    if fitting:
        state = {"knots": {}, "scale": {}}

    def smooth(name):
        values = d[[name]].to_numpy()
        if fitting:
            state["knots"][name] = np.percentile(values[train], np.linspace(0, 100, 4), axis=0).tolist()
        knots = np.asarray(state["knots"][name])
        fit = SplineTransformer(knots=knots, degree=3, extrapolation="constant",
                                include_bias=False).fit(knots)
        return fit.transform(values)

    def standardize(name, block):
        if fitting:
            state["scale"][name] = (block[train].mean(axis=0).tolist(),
                                    np.maximum(block[train].std(axis=0), 1e-6).tolist())
        center, scale = state["scale"][name]
        return (block - center) / scale

    d = d.assign(log_height=np.log1p(d.h))
    relative_az = np.deg2rad(d.tgt_az - d.sun_az)
    angle = np.cos(np.deg2rad(d.sun_sep))
    height_gate = d.h.to_numpy() / (1 + d.h.to_numpy())
    airmass = d.log_airmass.to_numpy()
    time = d.t_mid.to_numpy() / 4
    solar_alt = d.sun_alt_calc.to_numpy() / 60
    directions = np.column_stack((angle, np.cos(relative_az), np.sin(relative_az),
                                  d.tgt_az_cos, d.tgt_az_sin, d.sun_az_cos, d.sun_az_sin))
    geometry = np.column_stack((smooth("log_height"), smooth("log_airmass"), smooth("sun_alt_calc"),
                                directions, height_gate[:, None] * directions[:, :3],
                                height_gate * airmass, height_gate * solar_alt, airmass * solar_alt))
    season = d[["doy_sin", "doy_cos"]].to_numpy()
    time_terms = np.column_stack((smooth("t_mid"), season, time[:, None] * season,
                                  height_gate * time, airmass * time))
    proxies = standardize("proxies", d[SOLAR_PROXIES].to_numpy())
    solar = np.column_stack((proxies, height_gate[:, None] * proxies,
                             smooth("f107_t81"), smooth("eve_interp")))
    # Use the slow F10.7 and FISM2 terms and the measured Lyβ separately.
    illumination = np.column_stack((time, solar_alt, season, angle))
    solar_coupling = np.einsum("ij,ik->ijk", illumination, proxies[:, [1, 3, 4]])
    coupled = np.column_stack((solar_coupling.reshape(len(d), -1),
                              time[:, None] * directions[:, :3], solar_alt[:, None] * directions[:, :3],
                              height_gate[:, None] * season))
    geometry = standardize("geometry", geometry)
    time_terms = standardize("time", time_terms)
    solar = standardize("solar", solar)
    coupled = standardize("coupled", coupled)
    blocks = {
        "geometry": geometry,
        "geometry_time": np.column_stack((geometry, time_terms)),
        "geometry_solar": np.column_stack((geometry, time_terms, solar)),
        "coupled": np.column_stack((geometry, time_terms, solar, coupled)),
    }
    return (blocks, state) if return_state else blocks


def _evaluate_physics(d, rays, scatter, cascade, designs, coefficients, solar_reference):
    amplitude, scale = designs
    amp_coeff = [coefficients[f"amp_{i}"] for i in range(amplitude.shape[1])]
    scale_coeff = [coefficients[f"scale_{i}"] for i in range(scale.shape[1])]
    norm = np.exp(coefficients.log_norm + amplitude @ amp_coeff)
    density_scale = np.exp(coefficients.log_scale + scale @ scale_coeff)
    solar = np.exp(np.log(10) * coefficients.gamma * (d.eve_interp - solar_reference))
    return solar.to_numpy() * ((norm * rays.direct(density_scale[:, None]) + rays.diffuse) / (1 - cascade)
                            + coefficients.albedo * norm * scatter / 9.3)


def fold_physics(d, train, rays, scatter, cascade, designs, coefficients):
    return _evaluate_physics(d, rays, scatter, cascade, designs, coefficients, d.eve_interp.iloc[train].median())


def fit_correction(physics, design, field, flux, error, train, test, *, return_parameters=False):
    """Refit the smooth log multiplier and constant field backgrounds to Hα."""
    x = np.column_stack((np.ones(len(design)), design))
    n = x.shape[1]
    t_x, t_b = x[train], field[train]
    t_physics, t_flux, t_error = physics[train], flux[train], error[train]
    # A common zero-centered prior shrinks each standardized shape coefficient.
    penalty = np.eye(n)[1:] / .12

    def residual(p):
        geo = t_physics * np.exp(t_x @ p[:n])
        return np.r_[(geo + t_b @ p[n:] - t_flux) / t_error, penalty @ p[:n]]

    def jacobian(p):
        geo = t_physics * np.exp(t_x @ p[:n])
        measured = np.column_stack((geo[:, None] * t_x, t_b)) / t_error[:, None]
        return np.vstack((measured, np.column_stack((penalty, np.zeros((n - 1, field.shape[1]))))))

    start = np.r_[np.zeros(n), np.full(field.shape[1], 2.)]
    lower = np.r_[np.full(n, -.6), np.full(field.shape[1], -4.)]
    upper = np.r_[np.full(n, .6), np.full(field.shape[1], 15.)]
    fit = least_squares(residual, start, jac=jacobian, bounds=(lower, upper), loss="soft_l1", max_nfev=150)
    if not fit.success:
        raise RuntimeError(fit.message)
    if return_parameters:
        return fit.x[:n], fit.x[n:]
    return physics[test] * np.exp(x[test] @ fit.x[:n]), field[test] @ fit.x[n:]


def cv_predict(frame, folds):
    """Fit the coupled model on each training set and predict the held-out nights.

    The input contains the notebook's far-sky context columns. Returns the
    anchored total and the unanchored geocoronal and field terms in Rayleighs.
    """
    folds = list(folds)
    fold_id = np.empty(len(frame), dtype=int)
    for fold, (_, test) in enumerate(folds):
        fold_id[test] = fold
    frame = frame.assign(fold=fold_id)
    with threadpool_limits(limits=2):
        rays = physical.Rays.from_frame(frame, o2_screen=True)
        scatter = physical.scattered_sky(frame, o2_screen=True)
        cascade = physical.cascade_fraction(frame.h_km, frame.t_mid >= 0)
        designs = physical.best_design(frame)
        _, _, _, coefficients = physical.column_fit(frame, rays, *designs, scatter=scatter, cascade=cascade)
        coefficients = coefficients.set_index("fold")

        fields = pd.get_dummies(frame.field, dtype=float).to_numpy()
        flux = frame.R.to_numpy()
        error = np.hypot(frame.R_err.to_numpy(), .25)
        geo, background = np.empty(len(frame)), np.empty(len(frame))
        for fold, (train, test) in enumerate(folds):
            template = fold_physics(frame, train, rays, scatter, cascade, designs, coefficients.loc[fold])
            design = feature_blocks(frame, train)["coupled"]
            geo[test], background[test] = fit_correction(template, design, fields, flux, error, train, test)

    total, anchors = physical.leave_field_out(frame, geo, background)
    return {"total": total, "G": geo, "background": background, "anchors": anchors}


def _utc_jd(obstime):
    from astropy.time import Time

    if isinstance(obstime, Time):
        return np.asarray(obstime.utc.jd)
    value = np.asarray(obstime)
    if value.dtype.kind in "iuf":
        return value.astype(float)
    if value.dtype.kind == "O":
        value = value.astype(str)
    return np.asarray(Time(value, scale="utc").jd)


def _exposure_context(obstime, ra, dec, exptime_s, solar_dir):
    jd, ra, dec, duration = np.broadcast_arrays(_utc_jd(obstime), np.asarray(ra, float), np.asarray(dec, float),
                                               np.asarray(exptime_s, float))
    if (not all(np.isfinite(v).all() for v in (jd, ra, dec, duration))
            or np.any(np.abs(dec) > 90) or np.any(duration < 0)):
        raise ValueError("Use finite UTC times and coordinates, declinations in [−90°, 90°], and nonnegative durations.")
    if jd.size == 0:
        raise ValueError("Provide at least one pointing.")
    table = context.build_context_table(jd.ravel(), ra.ravel(), dec.ravel(), exptime_s=duration.ravel(),
                                        solar_dir=solar_dir)
    table["h_km"] = table.shadow_height_km
    table["h"] = table.h_km / 1000
    return context.add_context_columns(table)


def _in_range(frame):
    return (frame.tgt_alt.gt(15) & frame.sun_alt_calc.lt(-12) & frame.h.between(0, 15, inclusive="neither")
            & frame.solar_stale_days.le(3) & np.isfinite(frame[SOLAR_PROXIES]).all(axis=1))


def _half_night(jd):
    return 2 * np.floor(jd).astype(int) + ((jd % 1) * 24 >= 16.5)


def load_night_anchors(obstime, csv_path=DEFAULT_ANCHOR_CSV, *, exptime_s=context.EXPTIME_S):
    """Load calibrated far-sky anchors for the observing night of each target time.

    Accepts the notebook's far-sky CSV, including pandas-supported compressed
    files. UTC noon separates LCO nights. A night is assigned using the midpoint
    of each exposure. The target times follow predict_exposure's UTC convention.

    Drops failed line fits and rows with line errors outside (0, 1) R, as in
    the notebook. Returns an empty anchor table when no rows qualify. Call
    predict_night to apply the same-half-night, geometry, and WHAM-field cuts
    for each target. The CSV's optional expnum and exptime_s columns are kept.
    """
    jd, duration = np.broadcast_arrays(_utc_jd(obstime), np.asarray(exptime_s, dtype=float))
    if not np.isfinite(jd).all() or not np.isfinite(duration).all() or np.any(duration < 0):
        raise ValueError("Use finite UTC times and nonnegative, finite exposure durations.")
    nights = np.unique(np.floor(jd + duration / 172800))
    required = {"obstime", "sky_far_ra", "sky_far_dec", "sky_far_label", "sci_airmass",
                "skye_airmass", "skyw_airmass", "flux", "flux_err", "ok"}
    optional = {"fit_failed", "expnum", "exptime_s"}
    path = Path(csv_path).expanduser()
    try:
        rows = pd.read_csv(path, usecols=lambda name: name in required | optional)
    except FileNotFoundError as e:
        raise FileNotFoundError(f"Far-sky anchor CSV not found at {path}. "
                                "Provide the notebook's geocoronal_flux_far_sky.csv.") from e
    missing = required - set(rows.columns)
    if missing:
        raise ValueError(f"Far-sky anchor CSV is missing columns: {', '.join(sorted(missing))}")

    quality = rows.ok.eq(True) & rows.obstime.notna() & rows.sky_far_label.isin(["SkyE", "SkyW"])
    if "fit_failed" in rows:
        quality &= rows.fit_failed.eq(False)
    rows = rows.loc[quality].copy()
    extras = [name for name in ("expnum", "exptime_s") if name in rows]
    if rows.empty:
        return pd.DataFrame(columns=ANCHOR_COLUMNS + extras)

    ra, dec = rows.sky_far_ra, rows.sky_far_dec
    anchor_duration = rows.get("exptime_s", context.EXPTIME_S)
    midpoint = _utc_jd(rows.obstime) + anchor_duration / 172800
    sky_airmass = np.where(rows.sky_far_label.eq("SkyE"), rows.skye_airmass, rows.skyw_airmass)
    scale = FAR_SKY_TO_R * context.extinction_factor(sky_airmass, rows.sci_airmass)
    flux, error = rows.flux * scale, rows.flux_err * scale
    use = (np.isin(np.floor(midpoint), nights) & np.isfinite(ra) & np.isfinite(dec) & dec.abs().le(90)
           & np.isfinite(anchor_duration) & (anchor_duration >= 0) & np.isfinite(flux)
           & np.isfinite(sky_airmass) & (sky_airmass > 0)
           & np.isfinite(rows.sci_airmass) & rows.sci_airmass.gt(0)
           & error.between(0, 1, inclusive="neither"))
    anchors = rows.rename(columns={"sky_far_ra": "ra", "sky_far_dec": "dec"}).assign(R=flux, R_err=error)
    return anchors.loc[use, ANCHOR_COLUMNS + extras].sort_values("obstime", kind="stable").reset_index(drop=True)


@dataclass
class SemiEmpiricalModel:
    """Fitted physical template, spline basis, correction, and WHAM backgrounds."""

    physical_parameters: dict
    f107_stats: list
    solar_reference: float
    basis: dict
    correction: list
    field_backgrounds: dict
    training_jd: list

    @classmethod
    def fit(cls, data, *, solar_dir=None, exptime_s=context.EXPTIME_S, field_sep_max=1.0):
        """Fit the notebook's prepared far-sky frame or calibrated far-sky measurements.

        For raw coordinates supply obstime, ra, dec, R, R_err, and optionally
        exptime_s. R and R_err must already have the sky-airmass correction.
        Raw-coordinate rows outside the geometry, solar coverage, or WHAM
        field cuts are dropped. Apply line-fit quality flags before calling.
        """
        if {"obstime", "ra", "dec"}.issubset(data.columns) and "h" not in data:
            d = _exposure_context(data.obstime.to_numpy(), data.ra, data.dec,
                                  data.get("exptime_s", exptime_s), solar_dir)
            d[["R", "R_err"]] = data[["R", "R_err"]].to_numpy()
            d = d[_in_range(d) & d.field_sep.le(field_sep_max)]
        else:
            d = context.add_context_columns(data)
        d = d[np.isfinite(d.R) & np.isfinite(d.R_err) & d.R_err.gt(0)].reset_index(drop=True)
        if d.empty:
            raise ValueError("No usable far-sky measurements remain for the fit.")
        rows = np.arange(len(d))
        with threadpool_limits(limits=2):
            rays = physical.Rays.from_frame(d, o2_screen=True)
            scatter = physical.scattered_sky(d, o2_screen=True)
            cascade = physical.cascade_fraction(d.h_km, d.t_mid >= 0)
            values = d[["f107_lag1", "f107_t81"]].to_numpy()
            f107_stats = [values.mean(axis=0).tolist(), np.maximum(values.std(axis=0), 1e-6).tolist()]
            designs = physical.best_design(d, f107_stats=f107_stats)
            _, _, _, physical_fit = physical.column_fit(d, rays, *designs, scatter=scatter, cascade=cascade,
                                                        fit_all=True)
            parameters = physical_fit.iloc[0].drop(labels="fold")
            solar_reference = float(d.eve_interp.median())
            template = _evaluate_physics(d, rays, scatter, cascade, designs, parameters, solar_reference)
            blocks, basis = feature_blocks(d, rows, return_state=True)
            field = pd.get_dummies(d.field, dtype=float)
            coefficients, background = fit_correction(
                template, blocks["coupled"], field.to_numpy(), d.R.to_numpy(),
                np.hypot(d.R_err.to_numpy(), .25), rows, rows, return_parameters=True,
            )
        return cls(parameters.to_dict(), f107_stats, solar_reference, basis, coefficients.tolist(),
                   dict(zip(field.columns, background.tolist())), [float(d.jd.min()), float(d.jd.max())])

    def save(self, path=DEFAULT_MODEL):
        """Write the fitted numerical model and feature transforms as JSON."""
        Path(path).write_text(json.dumps({"version": 1, "model": vars(self)}, indent=2, allow_nan=False) + "\n")

    @classmethod
    def load(cls, path=DEFAULT_MODEL):
        """Load a fitted model JSON file."""
        saved = json.loads(Path(path).read_text())
        if saved["version"] != 1:
            raise ValueError(f"Unsupported semi-empirical model format {saved['version']}.")
        return cls(**saved["model"])

    def predict_parts(self, frame):
        """Return G and field background for a prepared frame with valid context."""
        if frame.empty:
            return np.empty(0), np.empty(0)
        d = context.add_context_columns(frame)
        rays = physical.Rays.from_frame(d, o2_screen=True)
        scatter = physical.scattered_sky(d, o2_screen=True)
        cascade = physical.cascade_fraction(d.h_km, d.t_mid >= 0)
        designs = physical.best_design(d, f107_stats=self.f107_stats)
        template = _evaluate_physics(d, rays, scatter, cascade, designs,
                                     pd.Series(self.physical_parameters), self.solar_reference)
        design = feature_blocks(d, state=self.basis)["coupled"]
        correction = np.asarray(self.correction)
        geo = template * np.exp(correction[0] + design @ correction[1:])
        return geo, d.field.map(self.field_backgrounds).to_numpy()

    def predict_exposure(self, obstime, ra, dec, exptime_s=context.EXPTIME_S, *, solar_dir=None):
        """Build LCO context and return G in Rayleighs for each requested pointing."""
        frame = _exposure_context(obstime, ra, dec, exptime_s, solar_dir)
        frame["in_range"] = _in_range(frame)
        frame["in_training_dates"] = frame.jd.between(*self.training_jd)
        frame["G"], frame["background"] = np.nan, np.nan
        use = frame.in_range
        frame.loc[use, "G"], frame.loc[use, "background"] = self.predict_parts(frame.loc[use])
        return frame

    def predict_night(self, anchors=None, obstime=None, ra=None, dec=None, exptime_s=context.EXPTIME_S, *,
                      anchors_csv=None, solar_dir=None, field_sep_max=1.0):
        """Rescale G using valid far-sky anchors from other fields in the same half-night.

        Pass an anchor DataFrame or supply obstime, ra, and dec as keywords to
        load measurements from anchors_csv. The default CSV is beside this
        module. An empty anchor selection returns the context prediction.
        The returned sigma describes the anchor scale fit alone.
        """
        if any(value is None for value in (obstime, ra, dec)):
            raise TypeError("predict_night requires obstime, ra, and dec.")
        if anchors is not None and anchors_csv is not None:
            raise ValueError("Provide an anchor DataFrame or anchors_csv.")
        if anchors is None:
            anchors = load_night_anchors(obstime, DEFAULT_ANCHOR_CSV if anchors_csv is None else anchors_csv,
                                         exptime_s=exptime_s)
        target = self.predict_exposure(obstime, ra, dec, exptime_s, solar_dir=solar_dir)
        target["G_context"] = target.G
        target["G_night"] = target.G
        target["sigma"] = .2 * target.G
        target["scale"], target["n_anchors"] = 1., 0
        if anchors.empty:
            return target

        a = self.predict_exposure(anchors.obstime.to_numpy(), anchors.ra, anchors.dec,
                                  anchors.get("exptime_s", context.EXPTIME_S), solar_dir=solar_dir)
        a[["R", "R_err"]] = anchors[["R", "R_err"]].to_numpy()
        a = a[a.in_range & a.field_sep.le(field_sep_max) & np.isfinite(a.background)
              & np.isfinite(a.R) & np.isfinite(a.R_err) & a.R_err.gt(0)]
        half_night = _half_night(a.jd)
        for i, t in target[target.in_range].iterrows():
            use = half_night.eq(_half_night(t.jd))
            if t.field_sep <= field_sep_max:
                use &= a.field.ne(t.field)
            neighbors = a[use]
            prediction, scale, _, sigma, count = context.same_night_correction(
                t.jd * 24, t.G, neighbors.jd * 24, neighbors.G, neighbors.background,
                neighbors.R, neighbors.R_err,
            )
            target.loc[i, ["G_night", "scale", "sigma", "n_anchors"]] = prediction, scale, sigma, count
        return target


def _download_text(url, timeout):
    request = Request(url, headers={"User-Agent": "lvmsky-geocoronal/1.0"})
    with urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8-sig")


def _lasp_spectra(dataset, start, end, lower, upper, timeout):
    query = "&".join((f"time>={start.date()}", f"time<{end.date()}",
                      f"wavelength>={lower}", f"wavelength<={upper}"))
    csv = _download_text(f"{LASP_URL}/{dataset}.csv?{quote(query, safe='&=')}", timeout)
    frame = pd.read_csv(StringIO(csv))
    frame.columns = frame.columns.str.split(" ", n=1).str[0]
    frame["date"] = pd.to_datetime(frame.time.astype(str), format="%Y%j")
    if frame.empty:
        raise ValueError(f"LASP returned no {dataset} rows for {start.date()} through {end.date()}.")
    return frame


def download_solar_tables(start, end, *, directory=DEFAULT_SOLAR_DIR, timeout=90):
    """Refresh GFZ F10.7, FISM2 Lyβ, and SDO/EVE Lyβ for an inclusive UTC date range.

    Returns the cache directory for solar_dir. Pass a separate directory
    for a different date range if both sets of cached tables are needed.
    """
    start, end = (pd.Timestamp(v).normalize() for v in (start, end))
    if start.tzinfo is not None or end.tzinfo is not None or start > end:
        raise ValueError("Use an inclusive UTC date range such as 2024-01-01 through 2024-03-31.")
    gfz = _download_text(GFZ_URL, timeout)
    fism = _lasp_spectra("fism_daily_hr", start - pd.Timedelta(days=31),
                        end + pd.Timedelta(days=1), 102.54, 102.56, timeout)
    eve = _lasp_spectra("sdo_eve_ssi_l3", start - pd.Timedelta(days=4),
                       end + pd.Timedelta(days=5), 102.45, 102.71, timeout)
    lagged = fism[np.isclose(fism.wavelength, 102.55) & fism.irradiance.gt(0)].copy()
    lagged["irr_W_m2_nm"] = lagged.irradiance
    eve = eve[eve.irradiance.gt(0) & eve.precision.ge(0)].copy()
    # The training table sums the 13 daily 0.02 nm bins and averages their precision.
    eve["core_W_m2_nm"] = eve.irradiance.where(np.isclose(eve.wavelength, 102.56))
    line = eve.groupby("date").agg(core_W_m2_nm=("core_W_m2_nm", "first"),
                                   total=("irradiance", "sum"), precision=("precision", "mean"),
                                   bins=("wavelength", "nunique"))
    line = line.loc[line.bins.eq(13)].reset_index()
    line["integral_mW_m2"] = line.total * 0.02 * 1000
    if lagged.date.nunique() < 10 or len(line) < 2:
        raise ValueError("The provider returned too few FISM2 or complete EVE spectra to build the solar context.")

    directory = Path(directory).expanduser()
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=directory) as temp:
        staged = Path(temp)
        (staged / context.GFZ_DAILY.name).write_text(gfz)
        day, f107 = context._load_gfz(staged / context.GFZ_DAILY.name)
        if np.count_nonzero((day <= context._day_number([end])[0]) & np.isfinite(f107)) < 81:
            raise ValueError("The GFZ archive has too little valid F10.7 history.")
        for table in (lagged, line):
            table["mjd"] = context._day_number(table.date) + 40587
        lagged[["date", "mjd", "irr_W_m2_nm"]].to_csv(staged / context.LYB_DAILY.name, index=False)
        line[["date", "core_W_m2_nm", "integral_mW_m2", "precision", "mjd"]].to_csv(
            staged / context.EVE_DAILY.name, index=False,
        )
        for path in staged.iterdir():
            path.replace(directory / path.name)
    return directory
