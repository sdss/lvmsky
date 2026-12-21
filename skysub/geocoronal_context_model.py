"""Context model for the geocoronal H-alpha flux seen by the LVM far sky arm.

    F(h, ctx) = f0(ctx) * exp(-h / tau(ctx)) + B_field

h is the shadow height in Mm.  f0 > 0 is an MLP of the observing context, tau is bounded and
comes from a small MLP, and B_field is the background of each WHAM field (Galactic Halpha plus any constant), with a
shrinkage prior.  The geocoronal prediction is G = f0 exp(-h/tau) alone: the background is
fitted so that it does not leak into f0 and tau, and is not predicted for a science pointing.
Predictions use context only.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

HERE = Path(__file__).resolve().parent
GEO_DIR = HERE.parent / "notebooks" / "geocoronal_files"      # shadow_height_lib.py, darkest_WHAM_list.csv
GFZ_DAILY = HERE / "f107_kp_daily_gfz_2022on.txt"              # GFZ Potsdam: daily F10.7
LCO_LAT, LCO_LON, LCO_HEIGHT_M = -29.0146, -70.6926, 2380.0
LYB_DAILY = HERE / "lyb_fism2_daily.csv"                         # FISM2 daily, 102.5-102.6 nm bin (contains Lyman-beta)
EVE_DAILY = HERE / "lyb_eve_daily.csv"                           # SDO/EVE L3 daily, Lyman-beta line profile (LASP LISIRD)

FEATURE_GROUPS = {
    "time": ["t_mid", "sun_alt"],
    "sun_azimuth": ["sun_az_sin", "sun_az_cos"],
    "geometry": ["log_airmass", "tgt_az_sin", "tgt_az_cos", "cos_sun_sep"],
    "season": ["doy_sin", "doy_cos"],
    "solar_causal": ["f107_lag1", "f107_t81"],                   # F10.7 from days before the exposure's UT day: previous day, trailing 81-day mean
    "lyb_causal": ["lyb_lag1", "lyb_27"],                        # FISM2 Lyman-beta bin: previous day, trailing 27-day mean
    "eve": ["eve_interp"],                                       # SDO/EVE measured Lyman-beta line integral, interpolated to the exposure time
}
FINAL_GROUPS = tuple(FEATURE_GROUPS)
TAU_LO, TAU_HI = 0.5, 5.0   # Mm
EXPTIME_S = 900.0           # LVM science exposure; OBSTIME is the start


def _shadow_heights(jd, ra, dec):
    from astropy.time import Time
    from skyfield.api import load as sf_load
    sf_load.directory = str(Path.home() / ".cache" / "skyfield")   # keep de421.bsp out of the repo
    Path(sf_load.directory).mkdir(parents=True, exist_ok=True)
    if str(GEO_DIR) not in sys.path:
        sys.path.insert(0, str(GEO_DIR))
    from shadow_height_lib import shadow_calc
    sc = shadow_calc()
    # shadow_calc builds its Skyfield time with tt_jd, so it needs Terrestrial Time; callers pass UTC
    jd = Time(np.asarray(jd, dtype=float), format="jd", scale="utc").tt.jd
    out = np.empty(len(jd))
    for i, (r, d_, t) in enumerate(zip(ra, dec, jd)):
        sc.set_coordinates(r, d_); sc.update_time(jd=t)
        out[i] = np.ravel(sc.get_heights(return_heights=True, unit="km"))[0]
    return out


def extinction_factor(x_far, x_sci, wavelength=6562.8):
    """Factor that turns a sky flux from the stack into the flux above the atmosphere at the sky pointing's own airmass.

    The DRP corrects every fiber of a frame for atmospheric extinction at the *science* airmass (this is also what
    geocoronal_lib.py assumes), so the sky pointing needs 10^(0.4 k (X_sky - X_sci)), k in mag per airmass from lco_extinction.txt."""
    txt = np.genfromtxt(GEO_DIR / "lco_extinction.txt")
    k = np.interp(wavelength, txt[:, 0], txt[:, 1])
    return 10.0 ** (0.4 * k * (np.asarray(x_far, dtype=float) - np.asarray(x_sci, dtype=float)))


def _load_gfz(path=None):
    rows = []
    for line in Path(path or GFZ_DAILY).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        t = line.split()
        rows.append([float(v) for v in t[:28]])
    g = np.array(rows)
    date = pd.to_datetime(dict(year=g[:, 0].astype(int), month=g[:, 1].astype(int), day=g[:, 2].astype(int)))
    day = _day_number(date)
    f107 = pd.Series(np.where(g[:, 25] > 0, g[:, 25], np.nan)).interpolate().bfill().ffill().values
    return day, f107


def _day_number(dates):
    """Integer day count of calendar dates (days since 1970-01-01).  Exposure times are turned into the same count from their
    UTC Julian date, so no MJD is involved anywhere."""
    return (pd.to_datetime(pd.Series(dates)) - pd.Timestamp("1970-01-01")).dt.days.values


def _lagged(day_src, val, day_exp, lag=1, window=None, min_periods=1):
    """Daily series value for the UT day `lag` days before each exposure.  With `window`, the mean over that many calendar
    days ending on the lag day (days without data are skipped).  A day without data falls back to the last earlier valid day.
    Returns (value, age in days of the value used: 0 when the requested day itself is valid)."""
    src = pd.Series(np.asarray(val, dtype=float), index=np.asarray(day_src).astype(int))
    src = src[~src.index.duplicated()]
    days = pd.RangeIndex(int(src.index.min()), int(src.index.max()) + 1)
    daily = src.reindex(days)
    target = np.asarray(day_exp).astype(int) - lag
    valid_day = pd.Series(np.where(daily.notna(), days, np.nan), index=days).ffill()
    if window:
        daily = daily.rolling(window, min_periods=min_periods).mean()
    daily = daily.ffill()
    pos = np.clip(target - days[0], 0, len(days) - 1)
    age = target - valid_day.values[pos]
    age = np.where(np.isfinite(age), age, np.inf)           # nothing valid at or before the requested day
    return daily.values[pos], np.maximum(age, 0.0)


def build_context_table(jd, ra, dec, wham_csv=None, exptime_s=EXPTIME_S, *, solar_dir=None):
    """Everything the model needs from an exposure: UT Julian date `jd` and far-arm pointing (ra, dec in degrees).

    Returns a DataFrame with the field, shadow height [km], observing geometry and the solar inputs.
    Set solar_dir to read refreshed tables with the same filenames as the repository snapshots."""
    import astropy.units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
    from astropy.time import Time
    jd, ra, dec = (np.asarray(v, dtype=float) for v in (jd, ra, dec))
    jd = jd + 0.5 * np.asarray(exptime_s, dtype=float) / 86400.0
    out = pd.DataFrame({"jd": jd})
    wham = pd.read_csv(wham_csv or GEO_DIR / "darkest_WHAM_list.csv", skipinitialspace=True)
    idx, sep, _ = SkyCoord(ra * u.deg, dec * u.deg).match_to_catalog_sky(SkyCoord(wham["ra[deg]"].values * u.deg, wham["dec[deg]"].values * u.deg))
    out["field"], out["field_sep"] = wham["name"].values[idx], sep.deg
    out["shadow_height_km"] = _shadow_heights(jd, ra, dec)
    loc = EarthLocation(lat=LCO_LAT * u.deg, lon=LCO_LON * u.deg, height=LCO_HEIGHT_M * u.m)
    t = Time(jd, format="jd", scale="utc")
    frame = AltAz(obstime=t, location=loc)
    tgt = SkyCoord(ra * u.deg, dec * u.deg).transform_to(frame)
    sun = get_sun(t).transform_to(frame)
    out["tgt_alt"], out["tgt_az"] = tgt.alt.deg, tgt.az.deg
    out["sun_alt_calc"], out["sun_az"], out["sun_sep"] = sun.alt.deg, sun.az.deg, tgt.separation(sun).deg
    # solar inputs: F10.7 and FISM2 from the UT day before the exposure (never a later one), EVE interpolated linearly in time
    # between its valid daily values (the model is only used within its training epoch, so later days are allowed).  A missing day
    # falls back to the last earlier valid day; `solar_stale_days` is the largest age of any input used (0 = all fresh).
    day_exp = np.floor(jd - 2440587.5).astype(int)          # UT calendar day of the exposure, from its time alone
    r_au = get_sun(t).distance.to_value(u.au)
    au_corr = -2 * np.log10(r_au)                  # irradiances normalized to 1 AU, scaled to the Earth-Sun distance of the exposure
    gfz, lyb, eve = (GFZ_DAILY, LYB_DAILY, EVE_DAILY)
    if solar_dir is not None:
        gfz, lyb, eve = (Path(solar_dir) / p.name for p in (gfz, lyb, eve))
    day_g, f107_g = _load_gfz(gfz)
    a, f1 = _lagged(day_g, f107_g, day_exp, 1, None); b, f2 = _lagged(day_g, f107_g, day_exp, 1, 81, min_periods=20)
    out["f107_lag1"], out["f107_t81"] = a, b
    ly = pd.read_csv(lyb)                         # FISM2 daily model, 102.5-102.6 nm bin (contains Lyman-beta), 1 AU
    a, l1 = _lagged(_day_number(ly.date), ly.irr_W_m2_nm.values, day_exp, 1, None); b, l2 = _lagged(_day_number(ly.date), ly.irr_W_m2_nm.values, day_exp, 1, 27, min_periods=10)
    out["lyb_lag1"], out["lyb_27"] = np.log10(a) + au_corr, np.log10(b) + au_corr
    ev = pd.read_csv(eve)                         # SDO/EVE L3 line integral 102.46-102.70 nm, mW m-2 at 1 AU
    eint = ev.integral_mW_m2.values.copy()
    eint[(ev.precision.values > 0.5) | (eint < 0.5 * np.nanmedian(eint))] = np.nan      # bad days are gaps, not interpolated
    ok = np.isfinite(eint)                                                  # each daily value sits at noon UT of its day
    order = np.argsort(_day_number(ev.date)[ok]); xs = (_day_number(ev.date)[ok] + 0.5 + 2440587.5)[order]; ys = eint[ok][order]
    out["eve_interp"] = np.log10(np.interp(jd, xs, ys)) + au_corr
    k = np.clip(np.searchsorted(xs, jd), 1, len(xs) - 1)
    e_age = np.minimum(np.abs(jd - xs[k - 1]), np.abs(xs[k] - jd))          # days to the nearest valid EVE sample
    out["solar_stale_days"] = np.max([f1, f2, l1, l2, e_age], axis=0)
    return out


def add_context_columns(d: pd.DataFrame) -> pd.DataFrame:
    """Derive the model inputs from the measurement table (needs jd, sun_alt_calc or sun_alt, sun_az, tgt_alt, tgt_az, sun_sep)."""
    d = d.copy()
    if "sun_alt_calc" in d:                           # the same mid-exposure Sun altitude for training and prediction
        d["sun_alt"] = d["sun_alt_calc"]
    d["t_mid"] = ((d.jd % 1) * 24 - 16.5)            # hours from UT 04:30, close to local midnight
    d["sun_az_sin"], d["sun_az_cos"] = np.sin(np.radians(d.sun_az)), np.cos(np.radians(d.sun_az))
    d["log_airmass"] = np.log(1.0 / np.sin(np.radians(d.tgt_alt.clip(lower=10))))
    d["tgt_az_sin"], d["tgt_az_cos"] = np.sin(np.radians(d.tgt_az)), np.cos(np.radians(d.tgt_az))
    d["cos_sun_sep"] = np.cos(np.radians(d.sun_sep))
    doy = ((d.jd - 2451544.5) % 365.25) / 365.25 * 2 * np.pi
    d["doy_sin"], d["doy_cos"] = np.sin(doy), np.cos(doy)
    return d


class Standardizer:
    def __init__(self, columns):
        self.columns = list(columns)

    def fit(self, d):
        x = d[self.columns].values.astype(float)
        self.mu, self.sd = x.mean(0), x.std(0) + 1e-9
        return self

    def __call__(self, d):
        return torch.tensor((d[self.columns].values.astype(float) - self.mu) / self.sd, dtype=torch.float32)


def mlp(n_in, hidden, n_out=1, depth=2):
    layers, n = [], n_in
    for _ in range(depth):
        layers += [nn.Linear(n, hidden), nn.SiLU()]
        n = hidden
    layers.append(nn.Linear(n, n_out))
    return nn.Sequential(*layers)


class GeocoronalNet(nn.Module):
    def __init__(self, n_f0, n_tau, n_field, hidden=32, tau_net=False, f0_init=9.5, b_init=2.0, tail0=0.0, learn_tail=False):
        super().__init__()
        self.f0_net = mlp(n_f0, hidden)
        with torch.no_grad():
            self.f0_net[-1].weight.mul_(0.1)
            self.f0_net[-1].bias.fill_(float(np.log(f0_init)))
        self.tau_net = mlp(n_tau, 8, depth=1) if (tau_net and n_tau) else None
        if self.tau_net is not None:
            with torch.no_grad():
                self.tau_net[-1].weight.mul_(0.1)
                self.tau_net[-1].bias.zero_()
        self.tau_raw = nn.Parameter(torch.tensor(0.0))                  # sigmoid(0) -> mid-range; fixed up below
        self.b = nn.Parameter(torch.full((n_field,), float(b_init)))
        self.log_sig_int = nn.Parameter(torch.full((3,), float(np.log(0.3))))   # one per moon class
        self.tail = nn.Parameter(torch.tensor(float(tail0)), requires_grad=bool(learn_tail))   # field-independent geocoronal tail [R]

    def tau(self, x_tau):
        raw = self.tau_raw + (self.tau_net(x_tau).squeeze(-1) if self.tau_net is not None else 0.0)
        return TAU_LO + (TAU_HI - TAU_LO) * torch.sigmoid(raw)

    def geo(self, x_f0, x_tau, h):
        amplitude = torch.exp(self.f0_net(x_f0).squeeze(-1))
        return amplitude * torch.exp(-h / self.tau(x_tau)) + self.tail

    def forward(self, x_f0, x_tau, h, field):
        return self.geo(x_f0, x_tau, h) + field @ self.b


def student_t_nll(resid, s, nu=4.0):
    return torch.log(s) + 0.5 * (nu + 1) * torch.log1p((resid / s) ** 2 / nu)


def init_tau(net, tau0):
    p = (tau0 - TAU_LO) / (TAU_HI - TAU_LO)
    net.tau_raw.data.fill_(float(np.log(p / (1 - p))))


_POOL = {}


def _cv_job(args):
    """Worker: fit one (fold, seed) model on the CPU and predict the held-out rows."""
    cfg, seed, train, test = args
    torch.set_num_threads(1)
    m = GeocoronalModel(seeds=(seed,), device="cpu", **cfg).fit(train)
    G, bg = m.predict_parts(test)
    return dict(total=m.predict(test), G=G, background=bg)


def _cpu_pool(n_jobs):
    """Persistent pool of spawned workers (fork is unsafe once the GPU has been used)."""
    import multiprocessing as mp
    if n_jobs not in _POOL:
        _POOL[n_jobs] = mp.get_context("spawn").Pool(n_jobs)
    return _POOL[n_jobs]


class GeocoronalModel:
    """Fit/predict wrapper.  `groups` selects the context feature groups used by f0 (and tau if tau_net)."""

    def __init__(self, fields, groups=FINAL_GROUPS, tau_net=True,
                 hidden=32, epochs=1200, lr=3e-3, weight_decay=1e-4, lambda_b=0.05,
                 tau0=1.7, seeds=(0, 1, 2), nu=4.0, device="auto", tail0=0.0, learn_tail=False, h_in_f0=True):
        self.fields, self.groups = list(fields), list(groups)
        self.tau_net = tau_net
        self.hidden, self.epochs, self.lr, self.wd, self.lambda_b = hidden, epochs, lr, weight_decay, lambda_b
        self.tau0, self.seeds, self.nu = tau0, seeds, nu
        self.device = device
        self.tail0, self.learn_tail = tail0, learn_tail
        self.h_in_f0 = h_in_f0                                          # shadow height as an input of f0 (the amplitude is not a pure exp(-h/tau))
        self.cols = [c for g in self.groups for c in FEATURE_GROUPS[g]]

    def _config(self):
        cfg = dict(fields=self.fields, groups=self.groups, tau_net=self.tau_net, hidden=self.hidden, epochs=self.epochs, lr=self.lr,
                    weight_decay=self.wd, lambda_b=self.lambda_b, tau0=self.tau0, nu=self.nu, tail0=self.tail0, learn_tail=self.learn_tail,
                    h_in_f0=self.h_in_f0)
        return cfg

    def _dev(self):
        if self.device == "auto":
            return torch.device("mps" if torch.backends.mps.is_available() else "cuda" if torch.cuda.is_available() else "cpu")
        return torch.device(self.device)

    def _inputs(self, d):
        x = self.std(d)
        xt = self.std(d) if self.tau_net else torch.zeros(len(d), 0)
        if x.shape[1] == 0:                      # no features at all: a constant input (zero-width layers crash MPS)
            x = torch.ones(len(d), 1)
        h = torch.tensor(d.h.values, dtype=torch.float32)
        if self.h_in_f0:
            x = torch.cat([x, (h / 5.0)[:, None]], 1)
        fi = torch.tensor(np.stack([(d.field.values == f).astype(np.float32) for f in self.fields], 1))   # one-hot: matmuls
                                                                                                  # are far faster than gathers on MPS
        return x, xt, h, fi

    def fit(self, d):
        self.std = Standardizer(self.cols).fit(d) if self.cols else None
        if not self.cols:
            self.std = type("S", (), {"__call__": lambda s, dd: torch.zeros(len(dd), 0)})()
        dev = self._dev()
        x, xt, h, fi = [t.to(dev) for t in self._inputs(d)]
        y = torch.tensor(d.R.values, dtype=torch.float32, device=dev)
        s_stat = torch.tensor(d.R_err.values, dtype=torch.float32, device=dev)
        cls = torch.nn.functional.one_hot(torch.tensor(pd.Categorical(d.moon_class, categories=["moon down", "moon up, FLI<0.5", "moon up, FLI>=0.5"]).codes.astype(np.int64)), 3).float().to(dev)
        self.nets = []
        for seed in self.seeds:
            torch.manual_seed(seed)
            net = GeocoronalNet(x.shape[1], xt.shape[1], len(self.fields), self.hidden, self.tau_net,
                                tail0=self.tail0, learn_tail=self.learn_tail).to(dev)
            init_tau(net, self.tau0)
            named = dict(net.named_parameters())
            mlp_names = [n for n in named if n.endswith("weight") and ("f0_net" in n or "tau_net" in n)]
            mlp_params = [named[n] for n in mlp_names]
            other = [p for n, p in named.items() if n not in mlp_names and p.requires_grad]
            opt = torch.optim.AdamW([{"params": mlp_params, "weight_decay": self.wd},
                                     {"params": other, "weight_decay": 0.0}], lr=self.lr,
                                    fused=(dev.type != "cpu"))
            sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, self.epochs)
            for _ in range(self.epochs):
                opt.zero_grad()
                sig = torch.sqrt(s_stat ** 2 + (cls @ torch.exp(2 * net.log_sig_int)))
                loss = student_t_nll(y - net(x, xt, h, fi), sig, self.nu).mean()
                loss = loss + self.lambda_b * ((net.b - net.b.mean()) ** 2).sum() / len(y)
                loss.backward(); opt.step(); sched.step()
            self.nets.append(net.eval())
        return self

    @torch.no_grad()
    def predict(self, d, return_parts=False):
        """Context-only prediction G + B (ensemble mean); with return_parts also f0 and tau."""
        dev = next(self.nets[0].parameters()).device
        x, xt, h, fi = [t.to(dev) for t in self._inputs(d)]
        preds = [n(x, xt, h, fi).cpu().numpy() for n in self.nets]
        if return_parts:
            f0 = np.mean([torch.exp(n.f0_net(x).squeeze(-1)).cpu().numpy() for n in self.nets], 0)
            tau = np.mean([n.tau(xt).cpu().numpy() for n in self.nets], 0)
            return np.mean(preds, 0), f0, tau
        return np.mean(preds, 0)

    def cv_predict(self, d, folds, n_jobs=8):
        """Held-out predictions for every fold, fitting the (fold, seed) models in parallel worker processes on the CPU.

        A single model is small, so on one GPU the fits run one after another; on 8 CPU cores the same models finish about
        three times faster in total.  Each model is exactly what fit() would give.  folds are (train_idx, test_idx) pairs of
        positional indices.  Returns dict(total, G, background): the full prediction, the
        geocoronal part and the field background, averaged over the seeds."""
        cfg = self._config()
        folds = [(np.asarray(tr), np.asarray(te)) for tr, te in folds]          # materialize: an iterator would be consumed twice
        jobs = [(cfg, seed, d.iloc[tr], d.iloc[te]) for tr, te in folds for seed in self.seeds]
        pool = _cpu_pool(n_jobs)
        out = pool.map(_cv_job, jobs, chunksize=1)
        res = {k_: np.full(len(d), np.nan) for k_ in ("total", "G", "background")}
        nS = len(self.seeds)
        for fk, (tr, te) in enumerate(folds):
            part = out[fk * nS:(fk + 1) * nS]
            for k_ in res:
                res[k_][te] = np.mean([o[k_] for o in part], 0)
        if np.isnan(res["total"]).any():
            raise ValueError("cv_predict: %d rows are in no test fold" % int(np.isnan(res["total"]).sum()))
        return res

    @torch.no_grad()
    def predict_parts(self, d):
        """Split the prediction into the geocoronal part G = f0 exp(-h/tau) and the field background (ensemble means).
        total = G + background.  Used to rescale G with same-night measurements."""
        dev = next(self.nets[0].parameters()).device
        x, xt, h, fi = [t.to(dev) for t in self._inputs(d)]
        G = np.mean([n.geo(x, xt, h).cpu().numpy() for n in self.nets], 0)
        bg = np.mean([(fi @ n.b).cpu().numpy() for n in self.nets], 0)
        return G, bg

    # ------------------------------------------------------------------ persistence
    def save(self, path):
        """Write the fitted ensemble (configuration, standardizer, weights) to a single .pt file."""
        cfg = dict(self._config(), seeds=tuple(self.seeds), device=self.device)
        std = None if not self.cols else dict(columns=self.std.columns, mu=self.std.mu, sd=self.std.sd)
        dims = dict(n_f0=self.nets[0].f0_net[0].in_features, n_tau=(self.nets[0].tau_net[0].in_features if self.nets[0].tau_net is not None else 0),
                    n_field=len(self.fields))
        torch.save(dict(config=cfg, standardizer=std, dims=dims, states=[{k: v.cpu() for k, v in n.state_dict().items()} for n in self.nets]), path)

    @classmethod
    def load(cls, path):
        blob = torch.load(path, weights_only=False)
        m = cls(**blob["config"])
        if blob["standardizer"] is None:
            m.std = type("S", (), {"__call__": lambda s, dd: torch.zeros(len(dd), 0)})()
        else:
            st = blob["standardizer"]
            m.std = Standardizer(st["columns"]); m.std.mu, m.std.sd = st["mu"], st["sd"]
        dm = blob["dims"]
        m.nets = []
        for sd in blob["states"]:
            net = GeocoronalNet(dm["n_f0"], dm["n_tau"], dm["n_field"], m.hidden, m.tau_net)
            net.load_state_dict(sd); m.nets.append(net.to(m._dev()).eval())
        return m


def same_night_correction(t_target_h, G_target, t_h, G, background, R, R_err, sig_k=0.2, sig_a=0.4, sig_int=0.25, tau_h=1.0, k_min=0.2):
    """Rescale the geocoronal prediction of a target pointing with same-night far-arm measurements.

    The context model gives every pointing a geocoronal part G (f0 exp(-h/tau)) and a field background.  The other
    exposures of the night (times t_h in hours, measured flux R with error R_err, model parts G and background) fix a
    night-specific scale k of G and an additive term a by ridge regression, R - background ~ k G + a, with priors
    k ~ N(1, sig_k^2), a ~ N(0, sig_a^2 [R]) and weights exp(-|t - t_target| / tau_h) / (R_err^2 + sig_int^2).  The term a
    only absorbs the neighbors' background errors and is not carried to the target, whose background is the science signal.
    Neighbors with a non-finite value are dropped.  k is kept at or above k_min so the prediction stays positive.
    Returns (geocoronal prediction k G_target, k, a, 1-sigma uncertainty from the fit alone, number of neighbors used).
    With no usable neighbors it returns (G_target, 1, 0, sig_k G_target, 0)."""
    t_h, G, background, R, R_err = (np.asarray(v, dtype=float) for v in (t_h, G, background, R, R_err))
    ok = np.isfinite(t_h) & np.isfinite(G) & np.isfinite(background) & np.isfinite(R) & np.isfinite(R_err)
    t_h, G, background, R, R_err = t_h[ok], G[ok], background[ok], R[ok], R_err[ok]
    if len(t_h) == 0:
        return G_target, 1.0, 0.0, sig_k * G_target, 0
    w = np.exp(-np.abs(t_h - t_target_h) / tau_h) / (R_err ** 2 + sig_int ** 2)
    y = R - background
    kk, aa = 1.0 / sig_k ** 2, 1.0 / sig_a ** 2
    M = np.array([[np.sum(w * G * G) + kk, np.sum(w * G)], [np.sum(w * G), np.sum(w) + aa]])
    k, a = np.linalg.solve(M, np.array([np.sum(w * G * y) + kk, np.sum(w * y)]))
    k = max(float(k), k_min)
    return k * G_target, k, float(a), float(G_target * np.sqrt(np.linalg.inv(M)[0, 0])), int(len(t_h))


def predict_exposure(model, obstime, ra, dec, exptime_s=EXPTIME_S):
    """Geocoronal H-alpha (Rayleigh) for exposures given the UTC start time and the pointing, from context only.

    obstime: ISO string(s) such as "2024-03-15T02:30:00", an astropy Time, or UTC Julian date(s).  ra, dec in degrees.
    obstime, ra and dec are broadcast against each other.  exptime_s is the exposure duration; the geometry is evaluated at
    mid-exposure, as in training.  The prediction G = f0 exp(-h/tau) is the flux above the atmosphere at the pointing's own
    airmass.  It contains no background: the field background that the model fits is, for a science pointing, the signal.
    The frame has G, background (the fitted background of the nearest WHAM field: meaningful only for the sky measurements of those fields), f0, tau_km, shadow_height_km, solar_stale_days (age of the oldest solar input) and `in_range`, False
    where the pointing is outside what the model was trained on (target below 15 deg altitude, Sun above -12 deg, shadow
    height outside 0-15 Mm, or a solar input more than 3 days old); G is not reliable there."""
    from astropy.time import Time
    if isinstance(obstime, Time):
        jd = np.atleast_1d(obstime.utc.jd)
    else:
        arr = np.atleast_1d(obstime)
        jd = Time(list(arr), format="isot", scale="utc").jd if arr.dtype.kind in "US" or arr.dtype == object else arr.astype(float)
    ra, dec = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float)
    jd, ra, dec = np.broadcast_arrays(jd, ra, dec)
    ctx = build_context_table(jd, ra, dec, exptime_s=exptime_s)
    ctx["h"] = ctx.shadow_height_km / 1e3
    ctx = add_context_columns(ctx)
    ctx["G"], ctx["background"] = model.predict_parts(ctx)
    _, ctx["f0"], tau_mm = model.predict(ctx, return_parts=True)
    ctx["tau_km"] = tau_mm * 1e3
    ctx["in_range"] = ((ctx.tgt_alt > 15) & (ctx.sun_alt_calc < -12) & (ctx.h > 0) & (ctx.h < 15) & (ctx.solar_stale_days <= 3)).values
    return ctx


def predict_night(model, anchors, obstime, ra, dec, exptime_s=EXPTIME_S, field_sep_max=1.0, **kw):
    """Geocoronal H-alpha (Rayleigh) at a time and place, given the sky measurements of the same night.

    anchors: DataFrame with the far-sky measurements of the night, one row per exposure: obstime (UTC start), ra, dec
    (degrees), R (Rayleigh, extinction-corrected to the pointing's own airmass) and R_err.  An anchor is a measurement of
    one of the sky fields whose constant Milky Way background the model fitted (the WHAM fields); anchors more than
    `field_sep_max` degrees from every field are dropped, because their background is unknown.  The target can be anywhere:
    its background is not needed and not predicted.  obstime, ra, dec: the target(s).
    Each anchor gets the model's geocoronal part G and field background; the anchors fix a night-specific scale of G
    (same_night_correction) and the target's G is rescaled.  Returns a frame with G_context (no night information),
    G_night (rescaled), sigma (1-sigma from the scale fit), scale, n_anchors, and the columns of predict_exposure."""
    a = predict_exposure(model, anchors.obstime.values, anchors.ra.values, anchors.dec.values, exptime_s)
    keep = (a.field_sep.values <= field_sep_max) & np.isfinite(anchors.R.values)
    a, anchors = a[keep], anchors[keep]
    t = predict_exposure(model, obstime, ra, dec, exptime_s)
    out = t.copy()
    out["G_context"] = t.G.values
    res = [same_night_correction(tj * 24.0, g, a.jd.values * 24.0, a.G.values, a.background.values, anchors.R.values, anchors.R_err.values, **kw)
           for tj, g in zip(t.jd.values, t.G.values)]
    out["G_night"], out["scale"], _, out["sigma"], out["n_anchors"] = (np.array(v) for v in zip(*res))
    return out
