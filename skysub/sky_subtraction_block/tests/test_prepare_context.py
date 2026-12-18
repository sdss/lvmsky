"""The prepare-context step: which exposures need their context, which GNSS days are missing, how rows are stored."""
from __future__ import annotations

import numpy as np
import pytest

from skysub.sky_subtraction_block import prepare_context as step

inference, iono_corpus, ionosphere, roti, thermosphere = step._mlp()


def table(mjd, alt=60.0):
    """A context table with the columns ``ionosphere.context_table`` writes, for constant pointings."""
    mjd = np.asarray(mjd, np.float64)
    t = {"obstime_mjd": mjd, "sun_alt_conjugate": np.zeros(mjd.size, np.float32)}
    for role in ionosphere.ROLES:
        t |= {f"{role}_alt": np.full(mjd.size, alt, np.float32), f"{role}_az": np.full(mjd.size, 10.0, np.float32),
              f"{role}_ionex_source": np.full(mjd.size, "UQRG")}
        t |= {f"{role}_{f}": np.ones(mjd.size, np.float32) for f in ionosphere._TABLE_FEATURES}
    return t


@pytest.fixture
def tables(tmp_path, monkeypatch):
    monkeypatch.setattr(ionosphere, "CONTEXT_TABLE_DIR", tmp_path)
    monkeypatch.setattr(roti, "TABLE_DIR", tmp_path / "roti")
    monkeypatch.setattr(thermosphere, "TABLE_DIR", tmp_path / "thermosphere")
    caches = (ionosphere._bundled_tables, thermosphere.bundled_table, iono_corpus.stored)
    for cache in caches:
        cache.cache_clear()
    yield tmp_path
    for cache in caches:
        cache.cache_clear()


def pointing(mjd, alt):
    mjd, alt = np.asarray(mjd, float), np.asarray(alt, float)
    return {"obstime_mjd": mjd, "alt": {r: alt for r in ionosphere.ROLES},
            "az": {r: np.full(mjd.size, 10.0) for r in ionosphere.ROLES}}


def test_stored_new_low_and_clashing_exposures(tables):
    np.savez(tables / "iono_ctx_stack.npz", **table([60000.1, 60000.2]))
    kind = step.classify(pointing([60000.1, 60000.2, 60000.3, 60000.3, 60000.4], [60.0, 61.0, 60.0, 60.0, 2.0]))
    assert kind["stored"].tolist() == [True, False, False, False, False]
    assert kind["clash"].tolist() == [False, True, False, False, False]  # stored time, another pointing
    assert kind["new"].tolist() == [False, False, True, False, False]  # two frames of one time are one row
    assert kind["low"].tolist() == [False, False, False, False, True]


def test_gnss_days_are_those_with_a_station_day_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(roti, "ROTI_DIR", tmp_path)
    for station in roti.STATIONS:
        (tmp_path / f"{station}_60000_v2.npz").touch()
    (tmp_path / f"{roti.STATIONS[0]}_60001_v2.npz").touch()
    assert step.gnss_days([60000, 60001]) == [60001, 60002]


def test_rows_are_added_to_the_tables_of_a_name_and_read_back(tables, monkeypatch):
    monkeypatch.setattr(iono_corpus, "exposure_table", lambda iono, thermo, rt: {
        k: iono["obstime_mjd"] if k == "obstime_mjd" else np.zeros(iono["obstime_mjd"].size)
        for k in iono_corpus.EXPOSURE_COLUMNS})

    def parts(mjd):
        mjd = np.asarray(mjd, np.float64)
        return [table(mjd), {"obstime_mjd": mjd, "sci_roti_n": np.zeros(mjd.size, np.int32)},
                {"obstime_mjd": mjd, "f107a": np.ones(mjd.size)}]

    step.write("run", parts([60000.3, 60000.1]), [3, 1])
    files = step.write("run", parts([60000.2]), [2])  # a rerun with one more exposure
    for key in ("iono", "roti", "thermo", "corpus"):
        assert np.load(files[key])["obstime_mjd"].tolist() == [60000.1, 60000.2, 60000.3]
    assert np.load(files["corpus"])["expnum"].tolist() == [1, 2, 3]
    assert not list(tables.rglob(".*.part.npz"))
    for cache in (ionosphere._bundled_tables, iono_corpus.stored):
        cache.cache_clear()
    found, _ = ionosphere.context_from_tables(**{k: v for k, v in zip(
        ("mjd", "alt_by_role", "az_by_role"), pointing([60000.2, 60000.5], [60.0, 60.0]).values(), strict=True)})
    assert found.tolist() == [True, False]
    query = pointing([60000.2, 60000.2, 60000.2], [60.0, 60.05, 61.0])  # same exposure, site shift, other pointing
    found, rows = ionosphere.context_from_tables(query["obstime_mjd"], query["alt"], query["az"], expnum=[2, 2, 2])
    assert found.tolist() == [True, True, False] and ionosphere._bundled_tables()["expnum"][rows].tolist() == [2, 2]
    other = ionosphere.context_from_tables(query["obstime_mjd"], query["alt"], query["az"], expnum=[9, 9, 9])
    assert not other[0].any()
    assert iono_corpus.stored()["obstime_mjd"].tolist() == [60000.1, 60000.2, 60000.3]


def test_drpall_positions_equal_the_cframe_header(tmp_path):
    from astropy.io import fits
    from astropy.table import Table

    obstime, values = "2025-10-07T01:07:04.546", (327.5573, -30.2, 315.0, -45.5, 340.1, -10.8)
    header = fits.Header({"OBSTIME": obstime, "EXPOSURE": 47284})
    header.update(dict(zip(("SCIRA", "SCIDEC", "SKYERA", "SKYEDEC", "SKYWRA", "SKYWDEC"), values, strict=True)))
    frame = tmp_path / "lvmCFrame-00047284.fits"
    fits.PrimaryHDU(header=header).writeto(frame)
    catalogue = tmp_path / "drpall-test.fits"
    Table({"expnum": [47284, 47285], "obstime": [obstime, ""],
           **{c: [v, v] for c, v in zip(step.DRPALL_COLUMNS, values, strict=True)}}).write(catalogue)
    a, b = step.pointings([frame], workers=1), step.drpall_pointings(catalogue, [47284, 47285])
    assert b["expnum"].tolist() == [47284] and len(b["unreadable"]) == 1  # 47285 has no time
    assert a["obstime_mjd"].tolist() == b["obstime_mjd"].tolist()
    for role in ionosphere.ROLES:
        assert np.array_equal(a["alt"][role], b["alt"][role]) and np.array_equal(a["az"][role], b["az"][role])
