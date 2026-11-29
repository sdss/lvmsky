"""The training command of the sky-transfer ensemble: its configuration and its guards."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from mlp_predictor import train, trainer  # noqa: E402


def test_configuration_is_read_by_the_trainer_and_has_the_three_line_heads():
    cfg = train.train_config()
    read = trainer.Trainer._CONSUMED_CFG_KEYS | trainer.Trainer._OPTIONAL_CFG_KEYS
    assert set(cfg) <= read and trainer.Trainer._CONSUMED_CFG_KEYS <= set(cfg)
    assert cfg['iono_head_groups'] == cfg['iono_head_scores'] == train.LINE_HEADS
    assert {g: cfg['head_dim'][g] for g in train.LINE_HEADS} == {'iono_red': 64, 'iono_rec': 96, 'iono_n': 32}
    assert all(g in cfg['coef_err_sigma_floor_rel'] and g in cfg['group_weight_overrides'] for g in train.LINE_HEADS)
    assert len(cfg['ensemble_seeds']) == 10 and cfg['n_epochs'] == 400
    trainer.Trainer(cfg=cfg)  # the trainer accepts it


def test_existing_ensemble_is_not_overwritten(tmp_path, monkeypatch):
    out = tmp_path / 'ensemble.pt'
    out.write_bytes(b'kept')
    monkeypatch.setattr(train, 'train', lambda *a, **k: pytest.fail('training started'))
    with pytest.raises(SystemExit):
        train.main(['--decomp-root', str(tmp_path), '--stem', 'stack', '--output', str(out)])
    assert out.read_bytes() == b'kept'
