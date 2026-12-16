"""Check the files of every pipeline stage for one median stack: what exists, what is out of date, what to run.

    python -m mlp_predictor.check --decomp-root DIR --stem STEM [--ml-model-file F.pt] [--oi-model F.pkl]

(from ``skysub/``; the same as ``python -m skysub check`` from the repository root.)

Nothing is built, downloaded or changed.  Each stage gets one status:

    ok        the files exist and match the files they were built from
    MISSING   a file is not there; the line names the command that builds it
    STALE     a file is older than, or was built from other files than, the present files of the stage before it
    note      the stage can run, with a remark

Models are looked for in the standard locations unless a file is given: the model directory ``LVMSKY_MODELS``
(default ``skysub/models``) for the ensemble and the [O I] 6300 model, then ``skysub/oi6300_models`` for the
[O I] 6300 model.  A model belongs to the stack when the record beside it (``<file>.pt.corpus.json``,
``<name>.json``) names the stem.  The exit code is 1 when a stage is MISSING or STALE.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np

SKYSUB = Path(__file__).resolve().parents[1]
MODEL_DIR = Path(os.environ.get('LVMSKY_MODELS', SKYSUB / 'models'))
OI_MODEL_DIRS = (MODEL_DIR, SKYSUB / 'oi6300_models')
OI_DEFAULT = 'oi6300_model_oh_o2_5577_7774_8446_field_ens5'  # the default model of oi6300_build
OI_DEFAULT_NO_FIELD = 'oi6300_model_oh_o2_5577_7774_8446_ens5'  # its variant without the night field


def file_record(paths):
    """Identity of input files: size, and SHA-256 (16 hex) below 1 GB or the modification time above it."""
    out = {}
    for p in map(Path, paths):
        st = p.resolve().stat()
        if st.st_size < 1e9:
            h = hashlib.sha256()
            with open(p, 'rb') as fh:
                for block in iter(lambda: fh.read(1 << 20), b''):
                    h.update(block)
            out[p.name] = {'bytes': st.st_size, 'sha256_16': h.hexdigest()[:16]}
        else:
            out[p.name] = {'bytes': st.st_size, 'mtime': int(st.st_mtime)}
    return out


def changed_inputs(record, present):
    """Names of recorded input files that are missing or differ now; ``present`` maps file name to path."""
    bad = []
    for name, old in record.items():
        path = present.get(name)
        if path is None or not Path(path).exists():
            bad.append(f'{name} (missing)')
        elif file_record([path])[name] != old:
            bad.append(name)
    return bad


def _older(target, sources):
    """Names of ``sources`` modified after ``target`` was written."""
    t = Path(target).stat().st_mtime
    return [Path(s).name for s in sources if Path(s).exists() and Path(s).stat().st_mtime > t]


def _missing(files):
    return [Path(f).name for f in files if not Path(f).exists()]


def _find(given, directories, pattern, stem_of):
    """The model file: ``given``, or the files of the standard directories whose record names the stem."""
    if given:
        return [Path(given)], f'given: {given}'
    found = [f for d in directories if d.is_dir() for f in sorted(d.glob(pattern)) if stem_of(f)]
    return found, 'standard locations: ' + ', '.join(str(d) for d in directories)


def default_models(ensemble=None, oi_model=None, use_oi=True, oi_no_field=None, sky_extinction=None):
    """The ensemble and the two [O I] 6300 models that ``single`` / ``batch`` use: given files, else the standard ones.

    Ensemble: the only ``.pt`` of the model directory.  [O I] 6300 models: among the models of ``OI_MODEL_DIRS``
    built on the stack of the ensemble (its record) in its sky-extinction convention (``sky_extinction``, read from
    the ensemble when None), the night-field model (record ``sky_field`` not false) and the no-field model that
    stands in for it outside its corpus (``sky_field`` false): the default variant of each, else the only one;
    None when there is none or with ``use_oi=False``.  Several candidates are an error: the file must then be given.
    Returns ``(ensemble, oi_model, oi_no_field)``.
    """
    if ensemble is None:
        found = sorted(MODEL_DIR.glob('*.pt')) if MODEL_DIR.is_dir() else []
        if len(found) > 1:
            raise ValueError(f'{len(found)} ensembles in {MODEL_DIR}: give one with --ml-model-file')
        ensemble = found[0] if found else None
    if not use_oi:
        return ensemble, None, None
    if ensemble is None or (oi_model is not None and oi_no_field is not None):
        return ensemble, oi_model, oi_no_field
    stem = _json(f'{ensemble}.corpus.json').get('decomp_stem')
    if sky_extinction is None:
        sky_extinction = _ensemble_convention(ensemble)
    records = {f: _json(f.with_suffix('.json')) for d in OI_MODEL_DIRS if d.is_dir() for f in sorted(d.glob('*.pkl'))}
    records = {f: r for f, r in records.items() if (stem is None or r.get('stem') == stem)
               and (sky_extinction is None or r.get('sky_extinction', 'drp') == sky_extinction)}

    def pick(given, field, default, option):
        if given is not None:
            return given
        found = [f for f, r in records.items() if (r.get('sky_field') is not False) == field]
        found = [f for f in found if f.stem == default] or found
        if len(found) > 1:
            raise ValueError(f'{len(found)} [O I] 6300 models fit the ensemble: give one with {option}, '
                             'or --no-oi-model')
        return found[0] if found else None

    oi_model = pick(oi_model, True, OI_DEFAULT, '--oi-model')
    oi_no_field = pick(oi_no_field, False, OI_DEFAULT_NO_FIELD, '--oi-model-no-field')
    if oi_model is not None and oi_no_field is not None and Path(oi_model).resolve() == Path(oi_no_field).resolve():
        oi_no_field = None
    return ensemble, oi_model, oi_no_field


def _ensemble_convention(ensemble):
    """Sky-extinction convention of a saved ensemble; None when it cannot be read (SkyML checks it again)."""
    try:
        from .serialization import saved_sky_extinction
        return saved_sky_extinction(ensemble)
    except Exception:  # noqa: BLE001
        return None


def _json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}


def check(decomp_root, stem, ensemble=None, oi_model=None):  # noqa: C901
    """Return ``[(stage, status, lines)]`` for the stack ``decomp_root/stem``."""
    from astropy.io import fits

    from . import bubbles, data, iono_corpus, ionosphere, moon_model_cache, thermosphere
    from .config import DataConfig

    d = DataConfig(decomp_data_root=str(decomp_root), decomp_stem=stem)
    report = []

    def add(stage, status, *lines):
        report.append((stage, status, [x for x in lines if x]))

    # 1. median stack
    stack = [d.input_fits_flux, d.input_fits_meta, d.input_fits_for_basis]
    mjd = None
    if _missing(stack):
        add('medians', 'MISSING', f'not in {decomp_root}: {", ".join(_missing(stack))}',
            'run: python -m skysub medians')
    else:
        meta = fits.getdata(d.input_fits_meta, 'META')
        mjd = np.asarray(data._extract_obstime_mjd(meta, {n.upper(): n for n in meta.names}), dtype=np.float64)
        add('medians', 'ok', f'{mjd.size} exposures, MJD {np.nanmin(mjd):.1f} to {np.nanmax(mjd):.1f}')

    # 2. decomposition
    coef = [d.coef_fits(a) for a in ('sci', 'sky1', 'sky2')]
    decomp = coef + [d.decomp_fits(a) for a in ('sci', 'sky1', 'sky2')]
    if _missing(decomp):
        add('decompose', 'MISSING', f'not in {decomp_root}: {", ".join(_missing(decomp))}',
            'run: python -m skysub decompose')
    elif Path(d.input_fits_flux).exists() and any(_older(f, [d.input_fits_flux]) for f in decomp):
        add('decompose', 'STALE', 'the median stack is newer than the decomposition', 'run: python -m skysub decompose')
    else:
        add('decompose', 'ok', 'coefficients and decompositions of the three telescopes')

    # 3. context
    tables = iono_corpus.paths(stem)
    solar = data.solar_activity_path()
    lines, status = [f'tables in {ionosphere.CONTEXT_TABLE_DIR}'], 'ok'
    absent = _missing([*tables.values(), solar, bubbles.CALIBRATION])
    if absent:
        status = 'MISSING'
        hwm = ('built' if (thermosphere.HWM_DIR / 'src').is_dir()
               else 'not built: python -m mlp_predictor.thermosphere build-hwm')
        lines += [f'missing: {", ".join(absent)}',
                  'the build downloads the solar activity archive, IONEX maps and GNSS station-days into '
                  f'{ionosphere.CACHE_DIR} and needs HWM14 ({hwm})']
    else:
        built_from = {'iono': [d.input_fits_meta], 'roti': [tables['iono']], 'thermo': [tables['iono']],
                      'corpus': [tables['iono'], tables['roti'], tables['thermo'], *coef]}
        late = [f'{tables[k].name} is older than {n}' for k, src in built_from.items() for n in _older(tables[k], src)]
        corpus_mjd = np.load(tables['corpus'], allow_pickle=False)['obstime_mjd']
        end = data.load_solar_activity_table(verbose=False)['f107_mjd'][-1]
        if mjd is not None and np.nanmax(mjd) > end:
            late.append(f'the solar activity archive ends at MJD {end:.1f}, before the last exposure')
        status = 'STALE' if late else 'ok'
        n_stack = '' if mjd is None else f' of the {mjd.size} of the stack (rows without a valid pointing are left out)'
        lines += late or [f'corpus of {corpus_mjd.size} exposures{n_stack}',
                          f'solar activity to MJD {end:.1f}; nothing to download']
    add('context', status, *lines, status != 'ok' and 'run: python -m skysub context' + (' --force' * (not absent)))

    present = {Path(f).name: f for f in [*stack, *decomp, tables['corpus']]}

    # 4. [O I] 6300 model
    found, where = _find(oi_model, OI_MODEL_DIRS, '*.pkl',
                         lambda f: _json(f.with_suffix('.json')).get('stem') == stem)
    found = [f for f in found if f.stem == OI_DEFAULT] or found
    if not found or not found[0].exists():
        add('oi-model', 'MISSING', f'no [O I] 6300 model of this stack ({where})', 'run: python -m skysub oi-model')
    else:
        rec = _json(found[0].with_suffix('.json'))
        diff = changed_inputs(rec.get('input_files', {}), present) if rec.get('stem') == stem else None
        lines = [str(found[0])] + [f'also for this stack: {f.name}' for f in found[1:]]
        no_field = [f for f in _find(None, OI_MODEL_DIRS, '*.pkl', lambda f: _json(f.with_suffix('.json')).get(
            'stem') == stem and _json(f.with_suffix('.json')).get('sky_field') is False)[0]]
        lines.append(f'no-field model for exposures outside the corpus: {no_field[0].name}' if no_field else
                     'no no-field model of this stack: exposures outside its corpus keep the ML [O I] 6300 '
                     '(python -m skysub oi-model ... --no-sky-field)')
        if diff is None:
            add('oi-model', 'STALE', *lines, f'its record names the stack {rec.get("stem")!r}, not this one',
                'run: python -m skysub oi-model')
        elif diff:
            add('oi-model', 'STALE', *lines, 'built from other files: ' + ', '.join(diff),
                'run: python -m skysub oi-model')
        else:
            add('oi-model', 'ok', *lines, f'built {rec.get("created", "?")} from the present files')

    # 5. sky-transfer ensemble
    side = lambda f: _json(f'{f}.corpus.json')  # noqa: E731
    found, where = _find(ensemble, (MODEL_DIR,), '*.pt', lambda f: side(f).get('decomp_stem') == stem)
    cache = moon_model_cache.cache_path(d.decomp_prefix)
    train_needs = [not os.environ.get('LVMCORE_DIR') and 'to train: LVMCORE_DIR is not set',
                   not Path(cache).exists() and f'to train: the Moon and zodiacal model cache is built first ({cache})']
    if not found or not found[0].exists():
        add('train', 'MISSING', f'no ensemble of this stack ({where})', 'run: python -m skysub train', *train_needs)
    else:
        rec, lines = side(found[0]), [str(found[0])] + [f'also for this stack: {f.name}' for f in found[1:]]
        if len(found) > 1:
            lines.append('several ensembles: give one to single / batch with --ml-model-file')
        if not rec:
            add('train', 'note', *lines,
                'no record beside it (.pt.corpus.json): the stack it was trained on is unknown')
        elif rec.get('decomp_stem') != stem:
            add('train', 'STALE', *lines, f'trained on the stack {rec.get("decomp_stem")!r}, not this one',
                'run: python -m skysub train', *train_needs)
        elif 'input_files' in rec:
            diff = changed_inputs(rec['input_files'], present | {Path(f).name: f for f in tables.values()})
            add('train', 'STALE' if diff else 'ok', *lines,
                'trained on other files: ' + ', '.join(diff) if diff else f'{rec["rows"]} rows of the present files',
                diff and 'run: python -m skysub train', *(train_needs if diff else ()))
        else:  # trained before the input files were recorded: only the times can be compared
            late = _older(found[0], [*coef, *tables.values()])
            add('train', 'STALE' if late else 'ok', *lines,
                'older than ' + ', '.join(late) if late else
                f'{rec.get("rows")} rows; its record has no input files, so only the file times were compared',
                late and 'run: python -m skysub train', *(train_needs if late else ()))

    ready = all(s in ('ok', 'note') for stage, s, _ in report if stage in ('context', 'oi-model', 'train'))
    add('single, batch', 'ok' if ready else 'MISSING',
        'context tables, [O I] 6300 model and ensemble are in place' if ready else 'needs the stages above',
        ready and 'an exposure that is in no stored corpus still needs downloads for its context',
        ready and 'the plasma-bubble QA flag reads GNSS data from the download directory; --no-bubble-qa skips it')
    return report


def main(argv=None):
    ap = argparse.ArgumentParser(description='Check the files of every pipeline stage for one median stack. '
                                             'Builds, downloads and changes nothing.')
    ap.add_argument('--decomp-root', required=True, help='directory of the stack and its decomposition')
    ap.add_argument('--stem', required=True, help='file name of the stack without .fits')
    ap.add_argument('--ml-model-file', '--ensemble',
                    help=f'ensemble .pt (default: the one of this stack in {MODEL_DIR})')
    ap.add_argument('--oi-model', help='[O I] 6300 model .pkl (default: the one of this stack in '
                                       + ' or '.join(str(d) for d in OI_MODEL_DIRS) + ')')
    args = ap.parse_args(argv)
    report = check(args.decomp_root, args.stem, args.ml_model_file, args.oi_model)
    for stage, status, lines in report:
        print(f'{stage:<14} {status}')
        for line in lines:
            print(f'{"":<14}   {line}')
    raise SystemExit(any(s in ('MISSING', 'STALE') for _, s, _ in report))


if __name__ == '__main__':
    main()
