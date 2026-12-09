"""LVMSKY_DATA_ROOT and LVMSKY_SOLAR_ACTIVITY_DIR move the data and the solar-activity cache.

The variables are read at import, so every check runs in a fresh interpreter with the
environment it needs.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

SKYSUB = Path(__file__).resolve().parents[2]
REPO = SKYSUB.parent
BUNDLED = (SKYSUB / "sky_decomp" / "data").resolve()

PROBE_DATA = """
import json
from skysub.sky_decomp import lsf_reference, moon_zodi_model, pixel_weights
from skysub.sky_subtraction import reconstruction
print(json.dumps({
    "root": str(moon_zodi_model.DEFAULT_DATA_ROOT),
    "dir": str(moon_zodi_model.DEFAULT_DATA_DIR),
    "lsf": str(lsf_reference.BUNDLED_CALIBRATION),
    "sens": str(pixel_weights.sensitivity_dir()),
    "sens_arg": str(pixel_weights.sensitivity_dir("/explicit")),
    "templates": str(reconstruction.TEMPLATES),
}))
"""

PROBE_MLP = """
import json
from mlp_predictor import data
print(json.dumps({
    "recon": str(data._infer_base_dir_for_reconstruction()),
    "solar": str(data.SOLAR_ACTIVITY_CACHE_DIR),
}))
"""

VARIABLES = ("LVMSKY_DATA_ROOT", "LVMSKY_SOLAR_ACTIVITY_DIR")


def _probe(code, **settings):
    env = {k: v for k, v in os.environ.items() if k not in VARIABLES}
    env.update({k: str(v) for k, v in settings.items()})
    env["PYTHONPATH"] = os.pathsep.join([str(REPO), str(SKYSUB), env.get("PYTHONPATH", "")])
    out = subprocess.run([sys.executable, "-c", code], env=env, cwd=str(REPO),
                         capture_output=True, text=True, check=True).stdout
    return json.loads(out.strip().splitlines()[-1])


@pytest.fixture
def relocated_root(tmp_path):
    """A data root outside the code tree: a real directory whose entries link to the
    bundled data (so it resolves to itself, not to the bundle)."""
    root = tmp_path / "lvmsky_data"
    root.mkdir()
    for entry in BUNDLED.iterdir():
        (root / entry.name).symlink_to(entry, target_is_directory=entry.is_dir())
    return root.resolve()


def test_unset_uses_bundled_data():
    paths = _probe(PROBE_DATA)
    assert Path(paths["root"]) == BUNDLED
    assert Path(paths["dir"]) == BUNDLED / "moon_zodi"
    assert Path(paths["lsf"]) == BUNDLED / "lsf"
    assert Path(paths["sens"]) == BUNDLED / "sensitivity"
    assert Path(paths["templates"]) == BUNDLED


def test_data_root_moves_every_data_path(relocated_root):
    paths = _probe(PROBE_DATA, LVMSKY_DATA_ROOT=relocated_root)
    assert Path(paths["root"]) == relocated_root
    assert Path(paths["dir"]) == relocated_root / "moon_zodi"
    assert Path(paths["lsf"]) == relocated_root / "lsf"
    assert Path(paths["sens"]) == relocated_root / "sensitivity"
    assert Path(paths["templates"]) == relocated_root
    assert paths["sens_arg"] == "/explicit"


def test_mlp_predictor_paths(relocated_root, tmp_path):
    pytest.importorskip("torch")  # mlp_predictor imports torch
    paths = _probe(PROBE_MLP)
    assert paths["solar"] == "solar_activity_cache"
    solar = tmp_path / "solar"
    paths = _probe(PROBE_MLP, LVMSKY_DATA_ROOT=relocated_root, LVMSKY_SOLAR_ACTIVITY_DIR=solar)
    assert Path(paths["recon"]) == relocated_root
    assert Path(paths["solar"]) == solar
