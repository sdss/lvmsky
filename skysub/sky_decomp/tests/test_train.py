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


def _sky_triplet(convention, seed=3):
    """Synthetic airglow coefficients of SkyNear, SkyFar and Science in one extinction convention.

    Truth: zenith amplitude * van Rhijn * 10**(-0.4 k_airglow (X - 1)), with k_airglow = 0.4 k_stellar.
    'drp': every telescope times 10**(0.4 k X_sci) (the DRP sky-row bug); 'own': times 10**(0.4 k X_own).
    """
    import numpy as np

    from mlp_predictor import data

    rng = np.random.default_rng(seed)
    n, lam = 4000, np.repeat([4000.0, 5600.0, 7000.0, 8500.0], 6)
    groups = {'mesospheric': np.arange(lam.size)}
    names = ['alt', 'airmass']
    k = np.asarray(data._lco_extinction_k(lam), float)
    zenith = rng.lognormal(3.0, 0.5, (n, lam.size))
    ctx, coef = {}, {}
    for arm in ('near', 'far', 'sci'):
        alt = rng.uniform(30.0, 88.0, n)
        ctx[arm] = np.column_stack([alt, 1.0 / np.sin(np.radians(alt))])
    for arm in ('near', 'far', 'sci'):
        x = ctx[arm][:, 1:2]
        ground = zenith * data._van_rhijn_factor(ctx[arm][:, 0], 87.0)[:, None] * 10 ** (-0.4 * 0.4 * k * (x - 1.0))
        applied = ctx['sci'][:, 1:2] if convention == 'drp' else x
        coef[arm] = ground * 10 ** (0.4 * k * applied) * rng.lognormal(0.0, 0.02, ground.shape)
    return coef, ctx, names, groups, lam, k


@pytest.mark.parametrize('convention', ['drp', 'own'])
def test_geometry_scale_follows_the_extinction_convention_of_the_sky_medians(convention):
    """In both conventions the fit returns the airglow extinction and the three telescopes share one zenith value."""
    import numpy as np

    from mlp_predictor import data

    own = convention == 'own'
    coef, ctx, names, groups, lam, k = _sky_triplet(convention)
    table = data.fit_effective_extinction(coef['near'], coef['far'], ctx['near'], ctx['far'], names, groups, lam,
                                          n_wavelength_bins=4, verbose=False, sky_rows_own_airmass=own)
    assert table['ok'].all()
    np.testing.assert_allclose(table['k_eff'] / table['k_generic'], 0.4, atol=0.03)
    k_use, source = data.resolve_coef_extinction_k([f'c{i}' for i in range(lam.size)], lam, groups, fit_table=table,
                                                   verbose=False, sky_rows_own_airmass=own)
    assert set(source) == {'fitted'}
    np.testing.assert_allclose(k_use, (0.4 - own) * k, atol=0.03 * k.max())
    zenith = {arm: coef[arm] / data.airglow_geometry_scale(ctx[arm], names, groups, lam.size, lam, k_use)
              for arm in coef}
    for arm in ('near', 'far'):  # the sky-to-Science ratio carries no airmass term
        ratio = np.log10(zenith['sci'] / zenith[arm])
        slope = np.polyfit((ctx['sci'][:, 1] - ctx[arm][:, 1]).repeat(lam.size), ratio.ravel(), 1)[0]
        assert abs(slope) < 0.002


def test_drp_rule_on_own_airmass_medians_counts_the_stellar_correction_twice():
    """The guard this change exists for: without the convention the Science/sky ratio keeps an airmass slope."""
    import numpy as np

    from mlp_predictor import data

    coef, ctx, names, groups, lam, k = _sky_triplet('own')
    table = data.fit_effective_extinction(coef['near'], coef['far'], ctx['near'], ctx['far'], names, groups, lam,
                                          n_wavelength_bins=4, verbose=False)
    k_use, _ = data.resolve_coef_extinction_k([f'c{i}' for i in range(lam.size)], lam, groups, fit_table=table,
                                              verbose=False)
    np.testing.assert_allclose(k_use, 0.0)  # negative slopes are clipped to zero
    zenith = {arm: coef[arm] / data.airglow_geometry_scale(ctx[arm], names, groups, lam.size, lam, k_use)
              for arm in coef}
    blue = lam == 4000.0
    ratio = np.log10(zenith['sci'][:, blue] / zenith['near'][:, blue])
    slope = np.polyfit((ctx['sci'][:, 1] - ctx['near'][:, 1]).repeat(blue.sum()), ratio.ravel(), 1)[0]
    np.testing.assert_allclose(slope, 0.4 * 0.6 * k[blue][0], rtol=0.05)
