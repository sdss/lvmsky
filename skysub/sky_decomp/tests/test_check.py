"""The file check of the pipeline stages: input records and the search for models of a stack."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from mlp_predictor import check  # noqa: E402


def test_changed_inputs_names_edited_and_missing_files(tmp_path):
    a, b = tmp_path / 'a.fits', tmp_path / 'b.npz'
    a.write_bytes(b'one')
    b.write_bytes(b'two')
    record = check.file_record([a, b])
    present = {'a.fits': a, 'b.npz': b}
    assert check.changed_inputs(record, present) == []
    a.write_bytes(b'ONE')  # same size, other content
    assert check.changed_inputs(record, present) == ['a.fits']
    b.unlink()
    assert check.changed_inputs(record, present) == ['a.fits', 'b.npz (missing)']


def test_models_of_a_stack_are_found_by_their_record_unless_a_file_is_given(tmp_path):
    for name, stem in (('mine.pt', 'stack'), ('other.pt', 'another')):
        (tmp_path / name).touch()
        (tmp_path / f'{name}.corpus.json').write_text(json.dumps({'decomp_stem': stem}))
    (tmp_path / 'unrecorded.pt').touch()
    of_stack = lambda f: check._json(f'{f}.corpus.json').get('decomp_stem') == 'stack'  # noqa: E731
    found, where = check._find(None, (tmp_path, tmp_path / 'absent'), '*.pt', of_stack)
    assert [f.name for f in found] == ['mine.pt'] and str(tmp_path) in where
    found, where = check._find(tmp_path / 'other.pt', (tmp_path,), '*.pt', of_stack)
    assert [f.name for f in found] == ['other.pt'] and where.startswith('given')


def test_default_models_are_the_standard_ones_unless_given_or_switched_off(tmp_path, monkeypatch):
    import pytest

    models, oi = tmp_path / 'models', tmp_path / 'oi'
    models.mkdir()
    oi.mkdir()
    monkeypatch.setattr(check, 'MODEL_DIR', models)
    monkeypatch.setattr(check, 'OI_MODEL_DIRS', (models, oi))
    assert check.default_models() == (None, None, None)  # nothing trained yet
    (models / 'net.pt').touch()
    (models / 'net.pt.corpus.json').write_text(json.dumps({'decomp_stem': 'stack'}))
    for name, stem in ((check.OI_DEFAULT, 'stack'), ('variant', 'stack'), ('old', 'another')):
        (oi / f'{name}.pkl').touch()
        (oi / f'{name}.json').write_text(json.dumps({'stem': stem}))
    default = (models / 'net.pt', oi / f'{check.OI_DEFAULT}.pkl', None)
    assert check.default_models() == default  # the model of the same stack, the default variant
    assert check.default_models(use_oi=False) == (default[0], None, None)
    assert check.default_models(oi_model=oi / 'old.pkl') == (default[0], oi / 'old.pkl', None)
    (oi / f'{check.OI_DEFAULT}.pkl').unlink()
    assert check.default_models() == (default[0], oi / 'variant.pkl', None)
    (oi / 'variant.pkl').unlink()
    assert check.default_models() == (default[0], None, None)  # no model of this stack: the network coefficient stays
    (models / 'second.pt').touch()
    with pytest.raises(ValueError, match='--ml-model-file'):
        check.default_models()


def test_default_models_pick_field_and_no_field_model_of_the_ensemble_convention(tmp_path, monkeypatch):
    import pytest

    models, oi = tmp_path / 'models', tmp_path / 'oi'
    models.mkdir()
    oi.mkdir()
    monkeypatch.setattr(check, 'MODEL_DIR', models)
    monkeypatch.setattr(check, 'OI_MODEL_DIRS', (models, oi))
    monkeypatch.setattr(check, '_ensemble_convention', lambda _: 'own')
    (models / 'net.pt').touch()
    (models / 'net.pt.corpus.json').write_text(json.dumps({'decomp_stem': 'stack'}))
    records = {check.OI_DEFAULT: ('stack', 'own', True), check.OI_DEFAULT_NO_FIELD: ('stack', 'own', False),
               'drp_field': ('stack', 'drp', True), 'drp_nofield': ('stack', None, False),
               'other_nofield': ('another', 'own', False)}
    for name, (stem, convention, field) in records.items():
        (oi / f'{name}.pkl').touch()
        record = {'stem': stem, 'sky_field': field} | ({'sky_extinction': convention} if convention else {})
        (oi / f'{name}.json').write_text(json.dumps(record))
    field, no_field = oi / f'{check.OI_DEFAULT}.pkl', oi / f'{check.OI_DEFAULT_NO_FIELD}.pkl'
    assert check.default_models() == (models / 'net.pt', field, no_field)
    assert check.default_models(use_oi=False) == (models / 'net.pt', None, None)  # --no-oi-model: both off
    given = check.default_models(oi_model=oi / 'x.pkl', oi_no_field=oi / 'y.pkl')
    assert given == (models / 'net.pt', oi / 'x.pkl', oi / 'y.pkl')
    # The 'drp' models (no record key means 'drp') belong to an ensemble of that convention.
    assert check.default_models(sky_extinction='drp') == (models / 'net.pt', oi / 'drp_field.pkl',
                                                          oi / 'drp_nofield.pkl')
    (oi / f'{check.OI_DEFAULT_NO_FIELD}.pkl').unlink()
    (oi / 'extra_nofield.pkl').touch()
    (oi / 'extra_nofield.json').write_text(json.dumps({'stem': 'stack', 'sky_extinction': 'own', 'sky_field': False}))
    (oi / 'more_nofield.pkl').touch()
    (oi / 'more_nofield.json').write_text(json.dumps({'stem': 'stack', 'sky_extinction': 'own', 'sky_field': False}))
    with pytest.raises(ValueError, match='--oi-model-no-field'):
        check.default_models()
