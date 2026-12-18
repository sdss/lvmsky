"""Atmospheric context of the exposures that will be sky-subtracted: the step before ``single`` / ``batch``.

    python -m skysub prepare-context --input-list cframes.txt --ionex-dir DIR --workers 8

For the selected CFrames (same selection as ``batch``) it brings everything external that the subtraction reads:

* GNSS station-days of every night (plasma-bubble QA flag), downloaded and reduced in parallel into
  ``IONEX_DIR/roti``; days that are there are skipped;
* the ionosphere, ROTI and thermosphere tables and the exposure columns of the corpus for the exposures that are
  in no stored table.  They are written to the table directory (``LVMSKY_IONO_TABLES``) under ``--name`` with the
  functions of the ``context`` step, so ``single`` / ``batch`` read them as they read the tables of a stack.

An exposure is identified as the subtraction identifies it: mid-exposure time of ``OBSTIME`` and the altitude and
azimuth of the Science, near and far telescopes.  An exposure whose time is stored with other pointings, or with a
telescope below ``ionosphere.MIN_TABLE_ALT_DEG``, cannot be stored and is reported.  The tables need the
``thermosphere`` extra and HWM14; without them the GNSS part is still done and the exposures left are reported.
"""
from __future__ import annotations

import argparse
import contextlib
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import io
import multiprocessing
import os
from pathlib import Path
import sys
import warnings

import numpy as np

TELESCOPES = ("Sci", "SkyE", "SkyW")


def _mlp():
    """The ``mlp_predictor`` modules; they need ``skysub/`` on the path, as in ``sky_subtraction.ml``."""
    skysub = str(Path(__file__).resolve().parents[1])
    if skysub not in sys.path:
        sys.path.insert(0, skysub)
    from mlp_predictor import inference, iono_corpus, ionosphere, roti, thermosphere
    return inference, iono_corpus, ionosphere, roti, thermosphere


def _header(path):
    """OBSTIME, exposure number and the three telescope positions of a CFrame; None when it cannot be read."""
    from astropy.io import fits

    from skysub.medians_computation.src.lvm_medians.stack import _coords

    try:
        header = fits.getheader(path, 0)
        position = [value for label in TELESCOPES for value in _coords(header, label)]
        return str(header["OBSTIME"]).strip(), int(header["EXPOSURE"]), position
    except (OSError, KeyError, ValueError):
        return None


def pointings(paths, workers=8, tick=lambda: None):
    """Time and telescope pointings of CFrames, as the subtraction derives them from the header.

    Returns ``expnum``, ``obstime_mjd`` and ``alt`` / ``az`` (role -> (n,) [deg], roles sci, near, far) of the
    readable frames with finite coordinates, and ``unreadable``, the paths of the others.
    """
    with ThreadPoolExecutor(workers) as pool:
        rows = []
        for row in pool.map(_header, paths):
            rows.append(row)
            tick()
    return _geometry(rows, [str(p) for p in paths])


DRPALL_COLUMNS = ("sci_ra", "sci_dec", "skye_ra", "skye_dec", "skyw_ra", "skyw_dec")


def drpall_pointings(catalogue, expnum):
    """The same as ``pointings`` for the exposures ``expnum``, from the drpall catalogue instead of the CFrames.

    The catalogue columns ``obstime`` and ``sci_ra`` ... ``skyw_dec`` hold the CFrame header values OBSTIME, SCIRA
    ... SKYWDEC.  An exposure without a time or a finite position is listed in ``unreadable``.
    """
    from astropy.table import Table

    table = Table.read(catalogue)
    columns = {name.lower(): name for name in table.colnames}
    missing = [c for c in ("expnum", "obstime", *DRPALL_COLUMNS) if c not in columns]
    if missing:
        raise ValueError(f"{catalogue} has no column {', '.join(missing)}")
    at = {int(e): i for i, e in enumerate(table[columns["expnum"]])}
    rows = []
    for e in expnum:
        row = table[at[int(e)]]
        obstime = row[columns["obstime"]]
        obstime = "" if np.ma.is_masked(obstime) else (
            obstime.decode() if isinstance(obstime, bytes) else str(obstime)).strip()
        position = [np.nan if np.ma.is_masked(row[columns[c]]) else float(row[columns[c]]) for c in DRPALL_COLUMNS]
        rows.append((obstime, int(e), position))
    return _geometry(rows, [f"exposure {int(e)} (no time or position in {Path(catalogue).name})" for e in expnum])


def _geometry(rows, labels):
    """Altitude and azimuth of the three telescopes from (OBSTIME, exposure, Sci/SkyE/SkyW RA, Dec) rows."""
    from astropy.time import Time

    inference, *_ = _mlp()
    good = [i for i, r in enumerate(rows) if r is not None and r[0] and np.isfinite(r[2]).all()]
    unreadable = [label for i, label in enumerate(labels) if i not in set(good)]
    if not good:
        return dict(expnum=np.zeros(0, int), obstime_mjd=np.zeros(0), alt={}, az={}, unreadable=unreadable)
    mjd = np.asarray(Time([rows[i][0] for i in good], scale="utc").mjd, np.float64)
    sci_ra, sci_dec, e_ra, e_dec, w_ra, w_dec = np.array([rows[i][2] for i in good], float).T
    east = (inference._angular_separation_deg(sci_ra, sci_dec, e_ra, e_dec)
            <= inference._angular_separation_deg(sci_ra, sci_dec, w_ra, w_dec))  # the near sky telescope is SkyE
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():  # its progress notes
        warnings.simplefilter("ignore")
        triplet = inference.build_triplet_from_pointings(
            obstime_mjd=mjd, sci_ra=sci_ra, sci_dec=sci_dec,
            sky_near_ra=np.where(east, e_ra, w_ra), sky_near_dec=np.where(east, e_dec, w_dec),
            sky_far_ra=np.where(east, w_ra, e_ra), sky_far_dec=np.where(east, w_dec, e_dec),
            sky_near_label=np.where(east, "SKYE", "SKYW"), sky_far_label=np.where(east, "SKYW", "SKYE"),
            verbose=False)
    names = [str(n) for n in triplet["ctx_names"]]
    column = lambda role, name: np.asarray(triplet[f"ctx_{role}"], np.float64)[:, names.index(name)]  # noqa: E731
    roles = ("sci", "near", "far")
    return dict(expnum=np.array([rows[i][1] for i in good]), obstime_mjd=mjd,
                alt={r: column(r, "alt") for r in roles},
                az={r: np.degrees(np.arctan2(column(r, "az_sin"), column(r, "az_cos"))) % 360.0 for r in roles},
                unreadable=unreadable)


def classify(p):
    """Which exposures are stored, can be stored (``new``), or cannot: ``low`` altitude, ``clash`` of time."""
    _, _, ionosphere, _, _ = _mlp()
    mjd = p["obstime_mjd"]
    stored, _ = ionosphere.context_from_tables(mjd, p["alt"], p["az"], expnum=p.get("expnum"))
    low = np.any([p["alt"][r] < ionosphere.MIN_TABLE_ALT_DEG for r in ionosphere.ROLES], axis=0)
    table = ionosphere._bundled_tables()
    clash = np.zeros(mjd.size, bool)
    if table is not None:  # a stored time is found first: another pointing at that time could never be read
        at = np.clip(np.searchsorted(table["obstime_mjd"], mjd), 0, table["obstime_mjd"].size - 1)
        clash = (np.abs(table["obstime_mjd"][at] - mjd) < 1e-9) & ~stored
    new = ~stored & ~low & ~clash
    new[new] = _first_of_each(mjd[new])  # two frames of one time are one row
    return dict(stored=stored, low=low & ~stored, clash=clash & ~low, new=new)


def _first_of_each(values):
    keep = np.zeros(values.size, bool)
    keep[np.unique(values, return_index=True)[1]] = True
    return keep


def gnss_days(nights):
    """UT days of the evening MJDs ``nights`` with a station-day missing in the cache."""
    _, _, _, roti, _ = _mlp()
    days = sorted({int(d) for n in nights for d in (n, n + 1)})
    return [d for d in days if not all((roti.ROTI_DIR / f"{s}_{d}_v2.npz").exists() for s in roti.STATIONS)]


def _fetch_day(day):
    """Download and reduce the station-days of one UT day; returns the stations that failed."""
    _, _, _, roti, _ = _mlp()
    return day, [s for s in roti.STATIONS if not roti._fetch_retry((s, day))]


def _night_tables(job):
    """Ionosphere, ROTI and thermosphere table rows of the exposures of one night, or the error."""
    night, mjd, alt, az = job
    _, _, ionosphere, roti, thermosphere = _mlp()
    try:
        iono = ionosphere.context_table(mjd, alt, az)
        return night, (iono, roti.context_rows(iono), thermosphere.context_rows(iono)), ""
    except Exception as error:  # noqa: BLE001 - one night must not stop the others
        return night, None, repr(error)


def thermosphere_ready():
    """Empty string when the thermosphere models can be used, else what is missing."""
    *_, thermosphere = _mlp()
    try:
        import pymsis  # noqa: F401
        import PyIRI  # noqa: F401
        thermosphere._hwm()
    except ImportError as error:
        return str(error)
    return ""


def _rows(table):
    return {k: np.asarray(v) for k, v in table.items() if np.ndim(v) == 1}


def write(name, parts, expnum):
    """Add the rows of ``parts`` (ionosphere, ROTI, thermosphere tables) to the tables of ``name``; returns paths."""
    _, iono_corpus, ionosphere, _, _ = _mlp()
    paths = iono_corpus.paths(name)
    tables = dict(zip(("iono", "roti", "thermo"), parts, strict=True))
    numbers = dict(zip(tables["iono"]["obstime_mjd"].tolist(), np.asarray(expnum).tolist(), strict=True))
    if all(p.exists() for p in paths.values()):  # an earlier run under this name: keep its rows
        old = np.load(paths["corpus"], allow_pickle=False)
        numbers = dict(zip(old["obstime_mjd"].tolist(), old["expnum"].tolist(), strict=True)) | numbers
        for key in tables:
            before = _rows(np.load(paths[key], allow_pickle=False))
            tables[key] = {k: np.concatenate([before[k], tables[key][k]]) for k in tables[key]}
    order = np.argsort(tables["iono"]["obstime_mjd"], kind="stable")
    tables = {key: {k: v[order] for k, v in t.items()} for key, t in tables.items()}
    corpus = iono_corpus.exposure_table(tables["iono"], tables["thermo"], tables["roti"])
    corpus = {k: corpus[k] for k in iono_corpus.EXPOSURE_COLUMNS}
    corpus["expnum"] = np.array([numbers[m] for m in corpus["obstime_mjd"].tolist()], np.int64)
    tables["iono"] |= {"ipp_height_km": ionosphere.IPP_HEIGHT_KM, "source_meta": f"prepare-context {name}"}
    temporary = {}
    for key, table in (*tables.items(), ("corpus", corpus)):
        paths[key].parent.mkdir(parents=True, exist_ok=True)
        temporary[key] = paths[key].with_name(f".{paths[key].stem}.{os.getpid()}.part.npz")
        np.savez_compressed(temporary[key], **table)
    for key, path in temporary.items():
        path.replace(paths[key])
    return paths


class _Progress:
    """Rich progress bars on a terminal, one line per finished stage otherwise."""

    def __init__(self):
        from rich.progress import (BarColumn, MofNCompleteColumn, Progress, TextColumn, TimeElapsedColumn,
                                   TimeRemainingColumn)

        self.bars = Progress(TextColumn("{task.description:<26}"), BarColumn(bar_width=None), MofNCompleteColumn(),
                             TextColumn("elapsed"), TimeElapsedColumn(), TextColumn("left"), TimeRemainingColumn(),
                             TextColumn("{task.fields[note]}"))
        self.say = self.bars.console.print

    def __enter__(self):
        self.bars.start()
        return self

    def __exit__(self, *_):
        self.bars.stop()

    def stage(self, title, total):
        task = self.bars.add_task(title, total=total, note="")
        return lambda note=None: self.bars.update(task, advance=1, **({} if note is None else {"note": note}))


def prepare(paths, name, workers=8, dry_run=False, drpall=None, expnum=None):
    """Run the step for CFrame ``paths``; returns the summary counts.

    With ``drpall`` the time and pointings of the exposures ``expnum`` are read from that catalogue and no CFrame
    is opened.
    """
    _, _, ionosphere, _, _ = _mlp()
    pool = lambda: ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn"))  # noqa: E731
    with _Progress() as progress:
        progress.say(f"Tables: {ionosphere.CONTEXT_TABLE_DIR}\nDownloads: {ionosphere.CACHE_DIR}")
        if drpall is not None:
            progress.say(f"Time and pointings from {drpall}")
            p = drpall_pointings(drpall, expnum)
        else:
            p = pointings(paths, workers, progress.stage("Read CFrame headers", len(paths)))
        mjd = p["obstime_mjd"]
        kind = classify(p) if mjd.size else {k: np.zeros(0, bool) for k in ("stored", "low", "clash", "new")}
        nights = np.unique(np.floor(mjd - 0.5).astype(int))
        days = gnss_days(nights)
        summary = dict(selected=len(paths), unreadable=len(p["unreadable"]), nights=int(nights.size),
                       stored=int(kind["stored"].sum()), new=int(kind["new"].sum()), low=int(kind["low"].sum()),
                       clash=int(kind["clash"].sum()), gnss_days=len(days), gnss_failed=0, prepared=0, failed=0,
                       not_stored=[(int(e), reason) for key, reason in (
                           ("low", "a telescope is below the altitude limit"),
                           ("clash", "its time is stored with other pointings")) for e in p["expnum"][kind[key]]],
                       unreadable_paths=p["unreadable"])
        progress.say(f"{summary['selected']} exposures, {summary['nights']} nights: {summary['stored']} exposures "
                     f"are in the stored tables, {summary['new']} need their context, {summary['gnss_days']} UT "
                     "days of GNSS data are not in the cache")
        if dry_run:
            return summary
        if days:
            tick = progress.stage("GNSS data, UT days", len(days))
            with pool() as jobs:
                for done in as_completed([jobs.submit(_fetch_day, d) for d in days]):
                    day, failed = done.result()
                    summary["gnss_failed"] += len(failed)
                    tick(f"MJD {day}" + (f": no {', '.join(failed)}" if failed else ""))
        if not kind["new"].any():
            return summary
        missing = thermosphere_ready()
        if missing:
            summary.update(failed=summary["new"], reason=missing)
            return summary
        new = np.flatnonzero(kind["new"])
        night = np.floor(mjd[new] - 0.5).astype(int)
        work = [(int(n), mjd[new[night == n]], {r: p["alt"][r][new[night == n]] for r in ionosphere.ROLES},
                 {r: p["az"][r][new[night == n]] for r in ionosphere.ROLES}) for n in np.unique(night)]
        tick = progress.stage("Context of new exposures", len(work))
        parts, errors = [], {}
        with pool() as jobs:
            for done in as_completed([jobs.submit(_night_tables, w) for w in work]):
                n, tables, error = done.result()
                if tables is None:
                    errors[n] = error
                else:
                    parts.append(tables)
                tick(f"night {n}" + (" failed" if error else ""))
        for n, error in sorted(errors.items()):
            progress.say(f"night {n}: {error}")
        if parts:
            joined = [{k: np.concatenate([_rows(part[i])[k] for part in parts]) for k in _rows(parts[0][i])}
                      for i in range(3)]
            number = dict(zip(mjd.tolist(), p["expnum"].tolist(), strict=False))
            files = write(name, joined, [number[m] for m in joined[0]["obstime_mjd"].tolist()])
            summary["prepared"] = int(joined[0]["obstime_mjd"].size)
            progress.say("Written: " + ", ".join(str(f) for f in files.values()))
        summary["failed"] = summary["new"] - summary["prepared"]
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="python -m skysub prepare-context", description=__doc__.split("\n\n")[0],
        epilog="Select the CFrames as for batch: paths, --input-list, or --redux-dir with --mjd / --expnum / "
               "--tileid / --all-exposures.")
    ap.add_argument("inputs", nargs="*", type=Path, help="CFrame paths")
    ap.add_argument("--input-list", type=Path, help="file with CFrame paths or exposure numbers, one per line")
    ap.add_argument("--redux-dir", "--cframe-root", dest="cframe_root", type=Path,
                    help="reduction directory with drpall-VERSION.fits and TILEGROUP/TILE/MJD")
    ap.add_argument("--drpall", type=Path, help="drpall-VERSION.fits catalogue")
    ap.add_argument("--sas-base-dir", type=Path, help="SAS mirror root containing sdsswork/")
    for name in ("expnum", "mjd", "tileid"):
        ap.add_argument(f"--{name}", action="append", help=f"{name} values or inclusive ranges, e.g. 60325:60330")
    ap.add_argument("--all-exposures", action="store_true", help="every exposure of the catalogue")
    ap.add_argument("--max-exposures", type=int, help="first N selected exposures")
    ap.add_argument("--ionex-dir", type=Path, help="directory of the downloads (default LVMSKY_IONEX_DIR, else "
                                                   "skysub/ionosphere_cache)")
    ap.add_argument("--name", default="exposures", help="name of the tables written for the new exposures "
                                                        "(default: exposures); a rerun adds to them")
    ap.add_argument("--workers", type=int, default=8, help="parallel downloads and computations (default 8)")
    ap.add_argument("--dry-run", action="store_true", help="count what is missing; download and write nothing")
    ap.add_argument("--positions-from-drpall", action="store_true",
                    help="read the time and the RA/Dec of the Science, SkyE and SkyW telescopes from the drpall "
                         "columns obstime, sci_ra ... skyw_dec instead of the CFrame headers; no CFrame is opened, "
                         "so the step runs where the CFrames are not. Needs catalogue selection")
    args = ap.parse_args(argv)
    if args.ionex_dir is not None:  # read by mlp_predictor.ionosphere at import; worker processes inherit it
        os.environ["LVMSKY_IONEX_DIR"] = str(args.ionex_dir.expanduser().resolve())
    if args.sas_base_dir is not None:
        os.environ["SAS_BASE_DIR"] = str(args.sas_base_dir.expanduser().resolve())
    from .planning import select_exposures

    try:
        entries, selection = select_exposures(
            inputs=args.inputs, input_list=args.input_list, drpall=args.drpall, sas_base_dir=args.sas_base_dir,
            cframe_root=args.cframe_root, expnum=args.expnum, mjd=args.mjd, tileid=args.tileid,
            all_exposures=args.all_exposures, max_exposures=args.max_exposures, missing_input="skip",
            defer_headers=True)
    except (ValueError, OSError, KeyError) as error:
        ap.error(str(error))
    if args.positions_from_drpall and "drpall" not in selection:
        ap.error("--positions-from-drpall needs --drpall, --redux-dir or an exposure-number list")
    drpall = Path(selection["drpall"]) if args.positions_from_drpall else None
    s = prepare([entry.input_path for entry in entries], args.name, args.workers, args.dry_run, drpall=drpall,
                expnum=[entry.expnum for entry in entries])
    print(f"Exposures: {s['selected']} selected, {s['stored']} already stored, {s['prepared']} prepared now, "
          f"{s['unreadable']} unreadable")
    for path in s["unreadable_paths"]:
        print(f"unreadable or without OBSTIME and telescope coordinates: {path}")
    for expnum, reason in s["not_stored"]:
        print(f"exposure {expnum:08d}: context not stored, {reason}")
    if s["low"] or s["clash"]:
        print(f"Cannot be stored: {s['low']} with a telescope below the altitude limit, {s['clash']} at a stored "
              "time with other pointings (listed above); batch computes their context itself")
    if s.get("reason"):
        print(f"Context of {s['failed']} exposures was not built, the thermosphere models are missing: {s['reason']}")
    elif s["failed"]:
        print(f"Context of {s['failed']} exposures was not built (errors above); run the command again")
    print(f"GNSS: {s['gnss_days']} UT days were missing" + ("" if args.dry_run else
                                                           f", {s['gnss_failed']} station-days could not be fetched"))
    raise SystemExit(int(not args.dry_run and bool(s["failed"] or s["gnss_failed"])))


if __name__ == "__main__":
    main()
