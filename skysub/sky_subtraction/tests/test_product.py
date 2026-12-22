"""FITS publication, protected destinations, fiber isolation and correction consistency."""

from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from skysub.sky_decomp.lsf_reference import load_survey_ascii_lsf
from skysub.sky_subtraction import pipeline
from skysub.sky_decomp import reliability as rel
from skysub.sky_subtraction.decomp_adapter import MedianFits
from skysub.sky_subtraction.io import Median
from skysub.sky_subtraction.product import MLCoefficients, ProductInputs, build_product, sha256, write_product
from skysub.sky_subtraction.rendering import render

LSF = Path(__file__).parents[2] / 'sky_decomp/data/lsf'


def test_output_is_reconstructible_and_atomic(tmp_path):
    wave = np.arange(3600.0, 9800.5, 0.5)
    ref = load_survey_ascii_lsf(LSF, 500)
    refs = [ref, deepcopy(ref)]
    n = len(wave)
    flux = np.full((3, n), 1e-14, dtype='f4')
    first = fits.PrimaryHDU()
    first.header['EXPOSURE'] = 1
    image = fits.ImageHDU(flux, name='FLUX')
    image.header['BUNIT'] = 'erg / (Angstrom s cm2)'
    source = tmp_path / 'lvmCFrame-00000001.fits'
    slit = Table(dict(fiberid=[500, 501, 502], telescope=['Sci', 'Sci', 'SkyE']))
    fits.HDUList(
        [
            first,
            image,
            fits.ImageHDU(np.full_like(flux, 1e30), name='IVAR'),
            fits.ImageHDU(np.zeros_like(flux, dtype='u1'), name='MASK'),
            fits.ImageHDU(wave, name='WAVE'),
            fits.ImageHDU(np.ones_like(flux), name='LSF'),
            fits.BinTableHDU(slit, name='SLITMAP'),
        ]
    ).writeto(source)
    raw = np.full_like(flux, 1e-15)
    sky = raw + raw / 2 + raw / 4
    sky[0, wave > 8000] = np.nan
    sky[2] = 3e-15
    sky[2, 5] = 1e-14
    results = {
        k: SimpleNamespace(lsf_state=ref, coef=np.ones(2), fit_status='Solved', reduced_chi2=1.0, t_o2=190.0)
        for k in ('Sci', 'SkyE', 'SkyW')
    }
    median_fits = MedianFits(
        labels=dict(sci='Sci', sky1='SkyE', sky2='SkyW'),
        results=results,
        reliability={},
        science_model=None,
        fit_mask=np.zeros(n, dtype='u1'),
        render_context=dict(settings={}, models=[dict(telescope=k) for k in results]),
        transmission=np.ones((3, n)),
    )
    inputs = ProductInputs(
        sky=sky,
        rows=np.array([0, 1]),
        arm_rows=np.array([2]),
        arm_states=[ref],
        adopted=refs,
        candidates=refs,
        qa=[dict(channel=ch, accepted=True, reason='insitu', fiberid=f) for f in [500, 501] for ch in 'RZ'],
        history=[],
        photometry=slit,
        sources=None,
        medians={k: Median(flux[0], np.ones(n), np.full(n, 2)) for k in results},
        median_fits=median_fits,
        initial_states=[ref, ref, ref],
        stack_meta=Table({'expnum': [1]}),
        ml=MLCoefficients(['a', 'b'], np.ones(2), np.ones(2) * 0.1, np.ones(2)),
        fit_mask=np.zeros(n, dtype='u1'),
    )
    dest = tmp_path / 'lvmSFrame-skyml-00000001.fits'
    before = sha256(source)
    write_product(source, dest, inputs, {})
    assert sha256(source) == before
    with fits.open(dest, checksum=True) as h:
        np.testing.assert_allclose(flux - h['SKY'].data, h['FLUX'].data, rtol=1e-6, equal_nan=True)
        assert all(
            n not in h
            for n in [
                'OBSFLUX',
                'SKY_IVAR',
                'SKY_RAW',
                'SKY_RES',
                'SKY_OH',
                'SKY_EPI',
                'SKY_SURVEY',
                'SKYML_VALID',
                'FIT_MODEL',
                'FIT_SKY',
                'FIT_CONT',
            ]
        )
        assert 'GAIA' in h and 'MED_QA' in h and 'CAND_LSF_COEF' in h and 'INIT_LSF_COEF' in h
        assert h['SKY'].header['BUNIT'] == h['FLUX'].header['BUNIT']
        assert np.all(h['IVAR'].data[0, wave > 8000] == 0)
        assert np.all(h['MASK'].data[0, wave > 8000] != 0)
        np.testing.assert_array_equal(h['SLITMAP'].data['skyml_applied'], [True, True, True])
        assert h['FLUX'].data[2, 5] == 0 and h['SKY'].data[2, 5] == np.float32(1e-14)
    # The in-memory product (used by the block method) equals what is published.
    memory = build_product(source, inputs, {})
    assert not memory[0].header['GAIAFB']
    results['SkyE'].fit_status = 'failed:cycle_1_continuum:InsufficientProgress'
    flagged = build_product(source, inputs, dict(
        fiber_selection={'SkyE': dict(fallback=True)},
        prediction_diagnostics={'reliability': [rel.RELIABILITY_GAIA_FALLBACK | rel.RELIABILITY_FIT_FAILED]}))
    flagged_path = tmp_path / 'flagged.fits'
    flagged.writeto(flagged_path)
    with fits.open(flagged_path) as h:
        assert h[0].header['GAIAFB'] and h[0].header['GAIAFBE']
        assert not h[0].header['GAIAFBS'] and not h[0].header['GAIAFBW']
        assert h[0].header['SKYMLREL'] & rel.RELIABILITY_GAIA_FALLBACK
        assert h[0].header['SKYMLREL'] & rel.RELIABILITY_FIT_FAILED
        assert h[0].header['MEDFITFL']
        assert h['MED_QA'].data['fit_status'][1] == results['SkyE'].fit_status
    results['SkyE'].fit_status = 'Solved'
    with fits.open(dest) as h:
        assert sorted(x.name for x in memory) == sorted(x.name for x in h)
        for name in ('FLUX', 'SKY', 'MED_COEF'):
            np.testing.assert_array_equal(memory[name].data, h[name].data)
        assert memory['ML_COEF'].data['coef'].dtype.kind == 'f' and memory['ML_COEF'].data['coef'].itemsize == 4
    existing = sha256(dest)
    with pytest.raises(FileExistsError):
        write_product(source, dest, inputs, {})
    assert sha256(dest) == existing
    assert not list(tmp_path.glob('.skyml-*.fits'))


def test_protected_destination_stops_before_input_read(tmp_path):
    output = tmp_path / 'lvmSFrame-skyml-00000001.fits'
    output.touch()
    with pytest.raises(FileExistsError):
        pipeline.run(tmp_path / 'lvmCFrame-00000001.fits', 'unused', output=output)
    with pytest.raises(ValueError, match='protect'):
        pipeline.run(tmp_path / 'lvmCFrame-00000001.fits', 'unused', output=tmp_path / 'lvmSFrame-00000001.fits')


def _fiber_work(reference, wave, survey_only=False):
    n = len(wave)
    return pipeline.FiberWork(
        model=None,
        wave=wave,
        flux=np.ones((1, n)),
        ivar=np.ones((1, n)),
        mask=np.zeros((1, n)),
        fiberids=np.array([500]),
        references={0: reference},
        comparison=reference,
        designs={},
        science_mask=np.zeros(n, bool),
        coef=None,
        oh_coef=None,
        arms=[],
        survey_only=survey_only,
        settings=pipeline.SETTINGS,
    )


def test_failing_fiber_fit_keeps_survey_lsf(monkeypatch):
    reference = load_survey_ascii_lsf(LSF, 500)
    reference.metrics['Z'] = dict(reference.metrics['Z'], quality='warning')
    wave = np.arange(3600.0, 9800.5, 0.5)

    def broken(*args):
        raise RuntimeError('solver crashed')

    monkeypatch.setattr(pipeline, 'fit_fiber', broken)
    monkeypatch.setattr(pipeline, 'sky_parts', lambda *args: SimpleNamespace(total=np.zeros(len(wave))))
    monkeypatch.setattr(pipeline, '_WORK', _fiber_work(reference, wave))
    result = pipeline._fiber_task(0)
    reasons = {r['channel']: r['reason'] for r in result.fit.qa}
    assert reasons == {'R': 'fiber_error:RuntimeError', 'Z': 'unusable_survey_fallback'}
    assert all(r['fiberid'] == 500 and r['input_row'] == 0 for r in result.fit.qa)
    np.testing.assert_array_equal(result.fit.adopted.coefficients['R'], reference.coefficients['R'])
    assert np.isnan(result.sky[wave >= 7454.0]).all() and np.all(result.sky[wave < 7454.0] == 0)


def _small_model():
    from skysub.sky_decomp.lsf_spline2d import SkyDecompLSFSpline2D
    from skysub.sky_decomp.lsf_surface_iterative import LSFSurfaceIterativeConfig

    data = Path(__file__).parents[2] / 'sky_decomp'
    wave = np.load(data / 'tests/data/lsf_surface_iterative_row837_n5_golden.npz')['wave'].astype(float)
    return SkyDecompLSFSpline2D(
        wave,
        lsf_sigma=0.7,
        base_dir=data / 'data',
        n_spline_knots=9,
        n_zodi_spline_knots=3,
        offset_half_width_angstrom=2.5,
        config=LSFSurfaceIterativeConfig(n_refinement_cycles=1, n_basis=4),
    )


def test_full_sky_lsf_tensor_matches_renderer_when_initial_profiles_differ():
    from skysub.sky_subtraction.fiber_lsf import sky_designs

    ref = load_survey_ascii_lsf(LSF, 500)
    model = _small_model()
    coefficient = np.full(len(model.design_names), 0.001)
    _, _, matrices = render(model, coefficient, ref)
    other = deepcopy(ref)
    for ch in 'RZ':
        c = other.coefficients[ch]
        other.coefficients[ch] = 0.8 * c + 0.1 * np.roll(c, 1, axis=0) + 0.1 * np.roll(c, -1, axis=0)
    render(model, coefficient, other)
    designs = sky_designs(model, coefficient, ref, matrices)
    expected, _, _ = render(model, coefficient, ref)
    for ch, (take, design) in designs.items():
        actual = (design['lines'] + design['solar']) @ ref.coefficients[ch].ravel() + design['fixed']
        np.testing.assert_allclose(actual, expected[take], rtol=1e-10, atol=1e-12)


def test_oh_coefficient_correction_equals_template_correction():
    """Rendering corrected coefficients must add exactly the fitted template corrections."""
    ref = load_survey_ascii_lsf(LSF, 500)
    model = _small_model()
    rng = np.random.default_rng(3)
    coefficient = rng.uniform(0.001, 0.01, len(model.design_names))
    _, components, matrices = render(model, coefficient, ref)
    templates = pipeline.line_templates(model, matrices, coefficient, atoms=False, o2=False)
    parameters = {
        name: 1 + rng.uniform(-0.01, 0.01) if name.endswith('_tilt') else 1 + rng.uniform(-0.2, 0.2)
        for name in templates
    }
    corrected = pipeline.corrected_coefficients(model, matrices, coefficient, parameters)
    actual = model._components_from_coef(corrected, matrices)['oh'] - components['oh']
    expected = sum((parameters[name] - 1) * template for name, template in templates.items())
    scale = np.max(np.abs(expected))
    np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-12 * scale)


def test_explicit_overwrite_replaces_only_after_successful_write(tmp_path):
    from skysub.sky_subtraction.product import publish
    output = tmp_path / "result.fits"
    original = b"previous result"
    output.write_bytes(original)

    class NewProduct:
        def writeto(self, path, **kwargs):
            assert output.read_bytes() == original
            fits.HDUList([fits.PrimaryHDU(np.arange(3.0))]).writeto(path, **kwargs)
            assert output.read_bytes() == original

    publish(NewProduct(), output, 0o644, overwrite=True)
    with fits.open(output) as hdus:
        np.testing.assert_array_equal(hdus[0].data, np.arange(3.0))
        assert hdus[0].verify_checksum() == 1
    assert not list(tmp_path.glob(".skyml-*.fits"))


def test_failed_overwrite_retains_previous_output_and_cleans_temporary(tmp_path):
    from skysub.sky_subtraction.product import publish
    output = tmp_path / "result.fits"
    output.write_bytes(b"previous result")

    class BrokenProduct:
        def writeto(self, path, **kwargs):
            Path(path).write_bytes(b"partial replacement")
            raise OSError("Simulated write failure")

    with pytest.raises(OSError, match="Simulated"):
        publish(BrokenProduct(), output, 0o644, overwrite=True)
    assert output.read_bytes() == b"previous result"
    assert not list(tmp_path.glob(".skyml-*.fits"))


def test_default_publication_refuses_a_destination_created_during_write(tmp_path):
    from skysub.sky_subtraction.product import publish
    output = tmp_path / "result.fits"

    class RacingProduct:
        def writeto(self, path, **kwargs):
            Path(path).write_bytes(b"new result")
            output.write_bytes(b"other writer")

    with pytest.raises(FileExistsError):
        publish(RacingProduct(), output, 0o644)
    assert output.read_bytes() == b"other writer"
    assert not list(tmp_path.glob(".skyml-*.fits"))


def test_bubble_flag_header():
    from skysub.sky_subtraction.product import set_bubble_flag

    header = fits.Header()
    set_bubble_flag(header, {'bubble': 1, 'telescopes': {'Sci': {'roti_max': 1.73, 'n_samples': 4},
                                                         'SkyE': {'roti_max': float('nan'), 'n_samples': 0}}})
    assert header['BUBBLE'] == 1 and header['ROTISCI'] == pytest.approx(1.73)
    assert header['ROTISKE'] == -1 and header['ROTISKW'] == -1
    set_bubble_flag(header := fits.Header(), None)
    assert 'BUBBLE' not in header  # older provenance: keyword absent means unknown
    assert rel.describe(rel.RELIABILITY_PLASMA_BUBBLE) == 'plasma_bubble'
    assert rel.RELIABILITY_PLASMA_BUBBLE & rel.RELIABILITY_WARNING_MASK


def test_ionospheric_context_header():
    from skysub.sky_subtraction.product import set_ionospheric_context

    header = fits.Header()
    set_ionospheric_context(header, {'ctx_names': ['alt', 'iono_log10_vtec', 'iono_hmf2'], 'ionex_source': ['UQRG']})
    assert header['IONCTX'] == 'map+thermosphere' and header['IONXSRC'] == 'UQRG'
    set_ionospheric_context(header := fits.Header(), {'ctx_names': ['iono_log10_vtec', 'iono_hmf2', 'iono_log10_roti_max']})
    assert header['IONCTX'] == 'map+thermosphere+roti'
    set_ionospheric_context(header := fits.Header(), {'ctx_names': ['alt']})
    assert header['IONCTX'] == 'none' and 'IONXSRC' not in header


def test_oi6300_header_and_step_that_never_raises():
    from types import SimpleNamespace

    from skysub.sky_subtraction.pipeline import oi6300_prediction
    from skysub.sky_subtraction.product import set_oi6300

    header = fits.Header()
    set_oi6300(header, dict(applied=True, log10_rayleigh=2.0))
    assert header['OI63SRC'] == 'oi-model' and header['OI63R'] == pytest.approx(100.0)
    set_oi6300(header := fits.Header(), dict(applied=False, reason='no value'))
    assert header['OI63SRC'] == 'skyml' and header['OI63R'] == -1
    set_oi6300(header := fits.Header(), None)
    assert 'OI63SRC' not in header  # no model supplied
    record = oi6300_prediction('missing.pkl', None, SimpleNamespace(failed_arms=['SkyE']))
    assert not record['applied'] and np.isnan(record['coef']) and 'SkyE' in record['reason']
    record = oi6300_prediction('missing.pkl', None, SimpleNamespace(failed_arms=[]))
    assert not record['applied'] and 'FileNotFoundError' in record['reason']


@pytest.mark.parametrize('expnum,source', [(1, 'oi-model'), (2, 'oi-model-nofield'), (3, 'skyml')])
def test_oi6300_night_field_model_falls_back_to_no_field_model_then_ensemble(monkeypatch, expnum, source):
    """Exposure 1 is in the corpus of the night field; 2 is not; 3 has no valid sky [O I] 6300 for either."""
    from types import SimpleNamespace

    from skysub.sky_subtraction.pipeline import oi6300_prediction
    from skysub.sky_subtraction.product import set_oi6300

    def load(path):
        field = 'field' in Path(path).name
        meta = dict(sky_extinction='drp' if 'drp' in Path(path).name else 'own', name=Path(path).stem)
        return SimpleNamespace(sky_field=field, meta=meta)

    def predict(model, expnum, **_):
        value = {1: 2.0, 2: np.nan if model.sky_field else 1.5, 3: np.nan}[expnum[0]]
        return dict(coef=[10 ** value / 7.0], log10_R=[value], out_of_range=[0], missing=[0],
                    in_corpus=[model.sky_field and expnum[0] == 1], lines_used={})

    monkeypatch.setattr(pipeline.oi6300.OI6300Model, 'load', staticmethod(load))
    monkeypatch.setattr(pipeline.oi6300_exposure, 'predict', predict)
    monkeypatch.setattr(pipeline.adapter, 'telescope_coords', lambda *a: (40., -30.))
    monkeypatch.setattr(pipeline, 'sha256', lambda path: 'hash')
    medians = SimpleNamespace(failed_arms=[], labels=dict(sci='Sci', sky1='SkyE', sky2='SkyW'),
                              science_model=SimpleNamespace(design_names=['ATOM_Or']),
                              results={k: SimpleNamespace(coef=np.ones(1)) for k in pipeline.TELESCOPES})
    frame = SimpleNamespace(header=dict(OBSTIME='2024-04-09T02:00:00', EXPOSURE=expnum))
    record = oi6300_prediction(('m_field.pkl', 'm.pkl'), frame, medians, download=False, sky_extinction='own')
    record['applied'] = np.isfinite(record['coef'])  # as predict_ifu sets it
    assert record['source'] == source
    assert len(record['tried']) == {'oi-model': 0, 'oi-model-nofield': 1, 'skyml': 2}[source]
    set_oi6300(header := fits.Header(), record)
    assert header['OI63SRC'] == source
    assert header.get('OI63MOD') == {'oi-model': 'm_field.pkl', 'oi-model-nofield': 'm.pkl', 'skyml': None}[source]
    assert header['OI63R'] == pytest.approx({'oi-model': 100.0, 'oi-model-nofield': 31.623, 'skyml': -1}[source])
    if source == 'oi-model-nofield':
        assert 'not in the corpus' in record['tried'][0]['reason']
    # A fallback model of the other convention, or one with the night field, is refused like the main model.
    for fallback, reason in (('m_drp.pkl', "'drp' sky medians"), ('m2_field.pkl', 'uses the night field')):
        record = oi6300_prediction(('m_field.pkl', fallback), frame, medians, download=False, sky_extinction='own')
        if source == 'oi-model':
            assert record['source'] == 'oi-model'
        else:
            assert record['source'] == 'skyml' and reason in record['reason']


@pytest.mark.parametrize('value,sigma', [(20., .01), (20., None), (20., 0.), (np.nan, .01)])
def test_oi_replacement_and_fallback_preserve_other_coefficients(monkeypatch, value, sigma):
    names = ['OH', 'ATOM_Or', 'continuum']
    ensemble = dict(coef_names=names, zodi_correction=pipeline.adapter.zodi_correction)
    monkeypatch.setattr(pipeline.serialization, 'load_ensemble', lambda _: ensemble)
    monkeypatch.setattr(pipeline.adapter, 'telescope_coords', lambda *a: (40., -30.))
    monkeypatch.setattr(pipeline, 'fwhm_grid', lambda *a: np.ones(3))
    calls = []

    def predict(*args, **kwargs):
        calls.append(kwargs['oi6300_coef'])
        return dict(coef=np.array([[1., 2., 3.]]), coef_std=np.array([[.1, .2, .3]]),
                    reliability=np.array([-1]))

    monkeypatch.setattr(pipeline.inference, 'predict_sky_from_minimal_inputs', predict)
    medians = SimpleNamespace(science_model=SimpleNamespace(design_names=names), failed_arms=[],
        labels=dict(sci='Sci', sky1='SkyE', sky2='SkyW'),
        results={k: SimpleNamespace(lsf_state=None, coef=np.ones(3)) for k in pipeline.TELESCOPES})
    frame = SimpleNamespace(header=dict(OBSTIME='2024-04-09T02:00:00', EXPOSURE=1, EXPTIME=900),
                            wave=np.arange(3))
    record = dict(coef=value, sigma_dex=sigma, applied=False)
    ml, diagnostics = pipeline.predict_ifu('test.pt', frame, medians, record)
    np.testing.assert_allclose(calls[0], [value], equal_nan=True)
    np.testing.assert_array_equal(ml.coef[[0, 2]], [1., 3.])
    np.testing.assert_array_equal(ml.coef_std[[0, 2]], [.1, .3])
    np.testing.assert_array_equal(ml.oh_coef, ml.coef)
    assert record['coef_ml'] == 2.
    assert record['applied'] == np.isfinite(value)
    assert ml.coef[1] == (value if np.isfinite(value) else 2.)
    expected = .2 if not np.isfinite(value) else np.nan if sigma is None else value * np.log(10.) * sigma
    np.testing.assert_allclose(ml.coef_std[1], expected, equal_nan=True)
    assert diagnostics['reliability'][0] == -1


def test_bubble_flag_read_from_context_tables(monkeypatch):
    table = {'obstime_mjd': np.array([60000.1, 60000.2])}
    roti_table = {}
    for role, alt in (('sci', 50.0), ('near', 60.0), ('far', 40.0)):
        table |= {f'{role}_alt': np.array([alt, alt]), f'{role}_az': np.array([10.0, 10.0]),
                  f'{role}_ipp_lat': np.array([-30.0, -30.0]),
                  f'{role}_ipp_lon': np.array([-70.0, -70.0])}
        roti_table |= {f'{role}_roti_max': np.array([0.2, 1.5 if role == 'far' else 0.1]),
                       f'{role}_roti_n': np.array([5, 3])}
    monkeypatch.setattr(pipeline.ionosphere, '_bundled_tables', lambda: table)
    monkeypatch.setattr(pipeline.roti, 'bundled_table', lambda: roti_table)
    alt = {'Sci': (50.0, 10.0), 'SkyE': (60.0, 10.0), 'SkyW': (40.0, 10.0)}
    quiet = pipeline._bubble_from_tables(60000.1, alt, 'SkyE', 1.0)
    assert quiet['source'] == 'context-table' and quiet['bubble'] == 0
    bubble = pipeline._bubble_from_tables(60000.2, alt, 'SkyE', 1.0)
    assert bubble['bubble'] == 1 and bubble['telescopes']['SkyW']['roti_max'] == 1.5
    assert pipeline._bubble_from_tables(60000.2, alt, 'SkyW', 1.0) is None  # near/far pointings do not match
    turned = alt | {'Sci': (50.0, 190.0)}
    assert pipeline._bubble_from_tables(60000.2, turned, 'SkyE', 1.0) is None  # same altitude, another azimuth
    assert pipeline._bubble_from_tables(60000.3, alt, 'SkyE', 1.0) is None  # not in the tables


@pytest.mark.parametrize('failed, expected', [((), 1.0), (('SkyE',), 2.0), (('SkyW',), 1.0)])
def test_halpha_velocity_is_measured_with_a_usable_sky_arm(monkeypatch, failed, expected):
    wave = np.array([6562.0, 6563.0])
    medians = {k: SimpleNamespace(flux=np.full(2, v), ivar=np.ones(2)) for k, v in
               (('Sci', 0.0), ('SkyE', 1.0), ('SkyW', 2.0))}
    fit = SimpleNamespace(lsf_state=None)
    fits_ = SimpleNamespace(science_model=None, results=dict.fromkeys(medians, fit), failed_arms=failed)
    zero = dict.fromkeys(('moon', 'zodi', 'oh'), np.zeros(2))
    monkeypatch.setattr(pipeline, 'render', lambda *a: (np.zeros(2), zero, {}))
    monkeypatch.setattr(pipeline, '_sky_arm', lambda *a: None)
    monkeypatch.setattr(pipeline.adapter, 'telescope_coords', lambda *a: (0.0, 0.0))
    monkeypatch.setattr(pipeline, 'protection_velocities', lambda *a: ())
    monkeypatch.setattr(pipeline, 'exposure_line_masks', lambda *a: None)
    monkeypatch.setattr(pipeline, 'residual_protection', lambda *a: {})
    monkeypatch.setattr(pipeline, 'sky_arm_residual_correction', lambda *a, **k: (np.zeros(2), {}))
    used = []

    def mask(stack, wave, science, sky, **kwargs):
        used.append(sky[0])
        raise StopIteration

    monkeypatch.setattr(pipeline.data, 'science_line_mask_rows', mask)
    frame = SimpleNamespace(wave=wave, header={})
    with pytest.raises(StopIteration):
        pipeline.estimate_corrections(frame, fits_, SimpleNamespace(coef=None), medians, None, 'SkyE')
    assert used == [expected]
