from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from typer.main import get_command
from typer.testing import CliRunner

from lvm_medians.cli import app
from lvm_medians.gaia import cache_status, derive_fiber_table, fetch_gaia
from lvm_medians.stack import (
    DRP_SKY_AIRMASS_FIXED,
    FIBER_ROLE_CODES,
    N_FIBERS,
    build_stack,
    gaia_clean_mask,
    gaia_ratio_clean_mask,
    read_manifest,
    scan_sframes,
    sky_extinction_factors,
)


def make_sframe(path: Path) -> None:
    wave = np.linspace(4000, 8000, 8, dtype=np.float32)
    flux = np.arange(1, 7, dtype=np.float32)[:, None] * np.ones((6, 8), dtype=np.float32)
    mask = np.zeros_like(flux, dtype=np.int32)
    mask[0, 0] = 1
    sky = np.ones_like(flux)
    slitmap = Table(
        {
            "fiberid": np.arange(1, 7),
            "ra": np.linspace(10, 11, 6),
            "dec": np.linspace(-2, -1, 6),
            "fibstatus": np.zeros(6, dtype=np.int16),
            "telescope": ["Sci", "Sci", "SkyE", "SkyE", "SkyW", "SkyW"],
            "targettype": ["science"] * 6,
        }
    )
    header = fits.Header(
        {
            "EXPNUM": 1,
            "DRPVER": "1.3.2",
            "BUNIT": "erg / (Angstrom s cm2)",
            "SCIAM": 1.2,
            "SKYEAM": 1.5,
            "SKYWAM": 1.2,
        }
    )
    fits.HDUList(
        [
            fits.PrimaryHDU(header=header),
            fits.ImageHDU(wave, name="WAVE"),
            fits.ImageHDU(flux, name="FLUX"),
            fits.ImageHDU(sky, name="SKY"),
            fits.ImageHDU(np.full_like(flux, 4), name="IVAR"),
            fits.ImageHDU(np.full_like(flux, 4), name="SKY_IVAR"),
            fits.ImageHDU(mask, name="MASK"),
            fits.ImageHDU(np.ones_like(flux), name="LSF"),
            fits.BinTableHDU(slitmap, name="SLITMAP"),
        ]
    ).writeto(path)


def test_manifest_masks_and_cli_defaults(tmp_path: Path) -> None:
    sframe = tmp_path / "lvmSFrame-00000001.fits"
    make_sframe(sframe)
    manifest = tmp_path / "sframes.txt"
    manifest.write_text(f"{sframe.name}\n", encoding="utf-8")
    assert read_manifest(manifest) == [(0, sframe)]
    data = Table(
        {
            "n_gaia_sources": [0, 1, 2],
            "gaia_g_n_valid_sources": [0, 1, 1],
            "gaia_g_flux": [0.0, 0.5, 0.5],
            "lvm_flux_g_err": [1.0, 1.0, 1.0],
            "lvm_flux_g_valid_fraction": [1.0, 1.0, 1.0],
        }
    )
    assert gaia_clean_mask(data, 1).tolist() == [True, True, False]
    command = get_command(app)
    assert set(command.commands) == {
        "scan",
        "fetch-gaia",
        "combine-gaia",
        "build-medians",
        "status",
    }
    fetch_params = {
        parameter.name: parameter.default for parameter in command.commands["fetch-gaia"].params
    }
    assert fetch_params["query_workers"] == 5
    build_params = {parameter.name for parameter in command.commands["build-medians"].params}
    assert "gaia_ratio_threshold" in build_params
    ratio_data = Table(
        {
            "n_gaia_sources": [0, 1, 1, 2],
            "gaia_g_n_valid_sources": [0, 1, 1, 1],
            "lvm_flux_plus_sky_g": [10.0] * 4,
            "lvm_flux_plus_sky_g_valid_fraction": [1.0] * 4,
            "ratio_gaia_to_lvm_flux_plus_sky_g": [np.nan, 0.1, 0.11, 0.05],
        }
    )
    assert gaia_ratio_clean_mask(ratio_data, 0.1).tolist() == [True, True, False, False]
    fibers, _ = derive_fiber_table(sframe, Table())
    for name in ("svo_g_photon_coverage", "svo_g_energy_coverage"):
        assert 0 < float(fibers[name][0]) <= 1

    assert fibers["lvm_flux_g_valid_fraction"][0] < fibers["lvm_flux_g_valid_fraction"][1]


def test_build_modes_and_combined_ivar(tmp_path: Path) -> None:
    sframe = tmp_path / "lvmSFrame-00000001.fits"
    make_sframe(sframe)
    manifest = tmp_path / "sframes.txt"
    manifest.write_text(f"{sframe}\n", encoding="utf-8")

    median = tmp_path / "median.fits"
    result = build_stack(manifest, median, workers=1)
    assert result["complete"]
    with fits.open(median, checksum=True) as hdul:
        assert len(hdul["META"].data) == 1
        assert {
            "pwv_med",
            "sci_airmass",
            "skye_airmass",
            "skyw_airmass",
            "sky_near_label",
            "sky_far_label",
            "moon_fli",
            "fibers_sci_used",
        } <= set(hdul["META"].columns.names)
        assert hdul["INPUT_STATUS"].data[0]["status"] == "OK"
        assert all(hdu.verify_checksum() == 1 for hdu in hdul if "CHECKSUM" in hdu.header)
        roles = hdul["FIBER_ROLE"].data
        assert roles.shape == (1, N_FIBERS) and roles.dtype == np.uint8
        assert hdul["FIBER_ROLE"].header["NFIBERS"] == N_FIBERS
        # No pointing headers: SkyE is the near arm.  Column j is fiberid j + 1.
        assert roles[0, :6].tolist() == [1, 1, 2, 2, 3, 3]
        assert not roles[0, 6:].any()
        # SkyE (X 1.5) moves from the DRP Science-airmass correction (X 1.2) to its own;
        # SkyW has the Science airmass and Science rows never change.
        curve = np.loadtxt(Path(__file__).parents[1] / "src/lvm_medians/data/lco_extinction.txt")
        k = np.interp(hdul["WAVE"].data, curve[:, 0], curve[:, 1])
        np.testing.assert_allclose(hdul["FLUX_SKY_NEAR"].data[0], 4.5 * 10 ** (0.4 * k * 0.3), rtol=1e-6)
        np.testing.assert_allclose(hdul["FLUX_SKY_FAR"].data[0], 6.5, rtol=1e-6)
        assert hdul[0].header["SKYEXT"] == "OWN"
        meta = hdul["META"].data[0]
        for role, column in (("sci", "fibers_sci_used"), ("sky_near", "fibers_sky_near_used"),
                             ("sky_far", "fibers_sky_far_used")):
            assert int(np.sum(roles[0] == FIBER_ROLE_CODES[role])) == meta[column]

    faintest = tmp_path / "faintest.fits"
    result = build_stack(manifest, faintest, workers=1, sci_percentile=50, sky_percentile=50)
    assert result["complete"]
    with fits.open(faintest) as hdul:
        # One fiber per telescope: the faintest, fiberids 1, 3 and 5.
        assert np.flatnonzero(hdul["FIBER_ROLE"].data[0]).tolist() == [0, 2, 4]
        assert hdul["FIBER_ROLE"].data[0, [0, 2, 4]].tolist() == [1, 2, 3]

    gaia_dir = tmp_path / "gaia"
    gaia_dir.mkdir()
    Table(
        {
            "expnum": [1] * 6,
            "fiberid": np.arange(1, 7),
            "n_gaia_sources": [1] * 6,
            "gaia_g_n_valid_sources": [1] * 6,
            "lvm_flux_plus_sky_g": [10.0] * 6,
            "lvm_flux_plus_sky_g_valid_fraction": [1.0] * 6,
            "ratio_gaia_to_lvm_flux_plus_sky_g": [0.1] * 6,
        }
    ).write(gaia_dir / "lvmGAIA-fibers-00000001.fits")
    ratio_output = tmp_path / "ratio.fits"
    result = build_stack(
        manifest,
        ratio_output,
        workers=1,
        gaia_dir=gaia_dir,
        gaia_ratio_threshold=0.1,
    )
    assert result["complete"]
    with fits.open(ratio_output) as hdul:
        assert hdul[0].header["GAIATHR"] == 0.1
        assert hdul["META"].data["gaia_ratio_threshold"][0] == 0.1
        assert hdul["FIBER_ROLE"].data[0, :6].tolist() == [1, 1, 2, 2, 3, 3]

    faint = tmp_path / "faint.fits"
    result = build_stack(manifest, faint, mode="faint-fibers", workers=1, fibers_per_telescope=1)
    assert result["complete"]
    with fits.open(faint) as hdul:
        assert hdul["FLUX"].data.shape == (3, 8)
        # Rows: Sci, SkyE, SkyW. Only the SkyE row is rescaled by its extinction factor.
        factor = 10 ** (0.4 * k * 0.3)
        np.testing.assert_allclose(hdul["IVAR"].data[[0, 2]], 2.0)
        np.testing.assert_allclose(hdul["IVAR"].data[1], 2.0 / factor**2, rtol=1e-5)
        np.testing.assert_allclose(hdul["FLUX"].data[1], 4.0 * factor, rtol=1e-6)
        assert hdul[0].header["NFIBTEL"] == 1


def test_sky_extinction_factors_follow_drp_version(monkeypatch) -> None:
    wave = np.array([4000.0, 8000.0])
    telescopes = np.array(["Sci", "SkyE", "SkyW"])
    header = fits.Header({"DRPVER": "1.3.2", "SCIAM": 1.2, "SKYEAM": 1.5, "SKYWAM": 1.2})
    factors = sky_extinction_factors(header, wave, telescopes)
    assert factors[0].tolist() == [1.0, 1.0] and factors[2].tolist() == [1.0, 1.0]
    assert np.all(factors[1] > 1.0) and factors[1, 0] > factors[1, 1]
    header["DRPVER"] = "9.9.9"  # unlisted: corrected as buggy, the build warns
    np.testing.assert_array_equal(sky_extinction_factors(header, wave, telescopes), factors)
    monkeypatch.setattr("lvm_medians.stack.DRP_SKY_AIRMASS_FIXED", DRP_SKY_AIRMASS_FIXED | {"9.9.9"})
    assert np.all(sky_extinction_factors(header, wave, telescopes) == 1.0)


def test_unverified_drpver_warns_in_build(tmp_path: Path, capsys) -> None:
    sframe = tmp_path / "lvmSFrame-00000001.fits"
    make_sframe(sframe)
    with fits.open(sframe, mode="update") as hdul:
        hdul[0].header["DRPVER"] = "1.3.3dev"
    manifest = tmp_path / "sframes.txt"
    manifest.write_text(f"{sframe}\n", encoding="utf-8")
    result = build_stack(manifest, tmp_path / "median.fits", workers=1)
    assert result["complete"] and result["unverified_drpver"] == ["1.3.3dev"]
    assert "WARNING: DRPVER ['1.3.3dev'] not verified" in capsys.readouterr().err
    assert fits.getheader(tmp_path / "median.fits")["SKYEXTW"] == "1.3.3dev"


def test_partial_build_records_bad_input(tmp_path: Path) -> None:
    good = tmp_path / "lvmSFrame-00000001.fits"
    bad = tmp_path / "lvmSFrame-00000002.fits"
    make_sframe(good)
    make_sframe(bad)
    with fits.open(bad, mode="update") as hdul:
        hdul["WAVE"].data += 1
    manifest = tmp_path / "sframes.txt"
    manifest.write_text(f"{good}\n{bad}\n", encoding="utf-8")

    output = tmp_path / "partial.fits"
    result = build_stack(manifest, output, workers=1)
    assert result["ok"] == 1 and result["error"] == 1 and not result["complete"]
    with fits.open(output) as hdul:
        assert not hdul[0].header["COMPLETE"]
        assert list(hdul["INPUT_STATUS"].data["status"]) == ["OK", "ERROR"]


def test_uncalibrated_sframe_is_skipped_without_tap_retries(tmp_path: Path) -> None:
    sframe = tmp_path / "lvmSFrame-00000001.fits"
    make_sframe(sframe)
    with fits.open(sframe, mode="update") as hdul:
        hdul[0].header["BUNIT"] = "electron / (Angstrom s)"
        hdul[0].header["FLUXCAL"] = "NONE"

    sframe_list = tmp_path / "sframes.txt"
    sframe_list.write_text(f"{sframe}\n", encoding="utf-8")
    cache_root = tmp_path / "gaia"
    sources_dir = cache_root / "sources"
    sources_dir.mkdir(parents=True)
    (cache_root / "gaia-failures.jsonl").write_text(
        '{"expnum": 1, "attempts": 22}\n', encoding="utf-8"
    )
    source_path = sources_dir / "lvmGAIA-sources-00000001.fits"
    fits.HDUList(
        [fits.PrimaryHDU(), fits.BinTableHDU(Table(), name="SOURCES")]
    ).writeto(source_path)

    result = fetch_gaia(
        sframe_list, cache_root, workers=1, retries=5, retry_failed=True
    )

    assert result["skipped"] == 1
    assert result["failed"] == 0
    assert (cache_root / "gaia-failures.jsonl").read_text(encoding="utf-8") == ""
    skipped = [
        json.loads(line)
        for line in (cache_root / "gaia-skipped.jsonl").read_text().splitlines()
    ]
    assert skipped[0]["expnum"] == 1
    assert "electron / (Angstrom s)" in skipped[0]["error"]

    status = cache_status(sframe_list, cache_root)
    assert status == {
        "sframes": 1,
        "ready": 0,
        "skipped": 1,
        "awaiting_download": 0,
        "failures": 0,
    }


def test_scan_takes_only_canonical_sframe_names(tmp_path: Path) -> None:
    night = tmp_path / "1.4.0-alpha/0011XX/11111/60177"
    night.mkdir(parents=True)
    names = [
        "lvmSFrame-00003469.fits",
        "lvmSFrame-00003469_1.3.2.fits",
        "lvmSFrame-00003470.fits.gz",
        "lvmSFrame-skyml-00003470.fits",
        "lvmCFrame-00003469.fits",
    ]
    for name in names:
        (night / name).touch()
    ignored: list[Path] = []
    paths = scan_sframes(tmp_path, ignored=ignored)
    assert [path.name for path in paths] == [
        "lvmSFrame-00003469.fits",
        "lvmSFrame-00003470.fits.gz",
    ]
    assert sorted(path.name for path in ignored) == [
        "lvmSFrame-00003469_1.3.2.fits",
        "lvmSFrame-skyml-00003470.fits",
    ]

    work = tmp_path / "work"
    arguments = ["--work-dir", str(work), "--no-progress", "scan", "--sframes-root", str(tmp_path)]
    result = CliRunner().invoke(app, arguments)
    assert result.exit_code == 0, result.output
    report = json.loads(result.output[result.output.index("{") :])
    assert report["files"] == 2 and report["ignored_names"] == 2
    assert len((work / "sframes.txt").read_text().splitlines()) == 2
