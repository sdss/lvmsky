# Sky subtraction procedure

Recorded on 2026-11-16. The user reported running the scan and median-build
commands below on Utah. This record does not assert their processing counts or
output quality. The decomposition command is the next step and has not been
run as part of this work.

## Stages and the files they hand over

Each stage is one command of `python -m skysub` (run from the repository root; `python -m skysub --help` lists
them, and the older module paths of each stage still work). It reads the files of the stages before it and writes its own; nothing is rebuilt by a
later stage. Stages 1 to 6 are run once per data set (a DRP version, or the same version with new exposures).
Stage 7 only reads the saved files.

| # | Stage | Command | Reads | Writes |
| --- | --- | --- | --- | --- |
| 1-2 | Medians | `python -m skysub medians` | SFrames of the DRP version | median stack `STEM.fits` |
| 3 | Decomposition | `python -m skysub decompose` | median stack, LSF references | coefficients of the three telescopes beside the stack |
| 4 | Context | `python -m skysub context` | decomposition; solar activity, IONEX, GNSS, thermosphere models | context tables and corpus in `LVMSKY_IONO_TABLES` |
| 5 | [O I] 6300 model | `python -m skysub oi-model` | decomposition, context tables | `<name>.pkl`, `.json`, `_cv.csv` |
| 6 | Sky-transfer network | `python -m skysub train` | decomposition, context tables | ensemble `.pt`, `.pt.corpus.json` |
| 7a | Context of the CFrames | `python -m skysub prepare-context` | CFrame headers; GNSS, IONEX, thermosphere models | GNSS station-days in the download directory; context tables of the exposures that are in no stored table |
| 7 | Sky subtraction | `python -m skysub single` / `batch` | CFrames, ensemble `.pt`, model `.pkl`, context tables | `lvmSFrame-skyml-block-<exposure>.fits` |

`python -m skysub check --decomp-root DIR --stem STEM` reports, for these stages, which files exist, which are
out of date and which command builds them (section "Check the files" below).

When the data set changes, run stages 1 to 6 again in this order and pass the new files to stage 7. To apply
trained models on another machine, copy the table directory, the `.pkl` and the `.pt` and run stage 7 only.

## Runtime and working directory

Use the configured Python 3.11 scientific environment on Utah. The module
commands below run from the repository root:

```bash
cd /uufs/chpc.utah.edu/common/home/u6058164/lvmsky
```

Before decomposition, copy the shared-LSF code changes and the complete
`skysub/sky_decomp/data/lsf/` CSV calibration bundle to this checkout. The
decomposition command also runs from the repository root. Data, calibration,
work and output paths are absolute.

## 1. Scan the Knox SFrames (user-reported run)

```bash
python -m skysub medians \
  --work-dir /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/gaia_fiber_matching_1.3.2_knox \
  scan \
  --sframes-root /uufs/chpc.utah.edu/common/home/sdss/sdsswork/lvm/spectro/redux/knox
```

This recursively finds and sorts `lvmSFrame-*.fits` and `.fits.gz` paths. It
creates the work directory and writes its `sframes.txt`; it does not compute
spectra or download Gaia data.

## 2. Build medians (user-reported run)

```bash
python -m skysub medians \
  --work-dir /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/gaia_fiber_matching_1.3.2_knox \
  build-medians \
  --gaia-fibers-dir /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/gaia_fiber_matching_1.3.2/gaia/fibers \
  --workers 20 \
  --gaia-ratio-threshold 0.01 \
  --output /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/lvmsframe_median_stack_1.3.2_knox_gaia1over100.fits
```

The command reads `sframes.txt` from the work directory and reuses individual
Gaia fiber caches. The `gaia1over100` selection is Gaia/LVM G-band flux ratio
at most 0.01; these ratios come from the existing cache rather than a new
measurement on Knox spectra. The median product includes `FIBER_ROLE`, which
records the physical fibers contributing to Science, Sky near and Sky far.

These commands do not apply the Knox header-quality criterion
`FMDIRECT == True`, `FMDRMODE == 'oh+bz'`, `FMQR1 < 1`, `FMQZ1 < 1`.
That selection must be established separately before using the resulting
decompositions as a training corpus.

## 3. Decompose Science and both Sky medians (next step)

```bash
python -m skysub decompose \
  /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/lvmsframe_median_stack_1.3.2_knox_gaia1over100.fits \
  --fit-model palacecorr-aijc-vnf-split-zodi-lsf-spline2d-solarblue \
  --blue-lsf reference \
  --lsf-calibration /uufs/chpc.utah.edu/common/home/u6058164/lvmsky/skysub/sky_decomp/data/lsf \
  --n-workers 20 \
  --pin-workers \
  --output-dir /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/sky_decomposition_1.3.2_knox/
```

One invocation fits all three roles: `sci`, `sky1` (near), and `sky2` (far).
The shared Sky Subtraction code loads per-fiber CSV profiles and averages
the measured profiles selected by each row's `FIBER_ROLE`. Blue remains fixed;
R/Z start from their selected-fiber CSV means and refine on the target spectrum.
The default refinement limit is 30 cycles, with earlier convergence permitted.

`--pin-workers` binds each worker process to one allowed logical CPU on Linux
using `sched_setaffinity`. With 20 available CPUs, the 20 workers are assigned
different CPUs. The flag is optional; removing it lets the operating system
schedule workers across the allowed CPUs. It does not change the fit settings.

The output directory is created automatically. After a successful ordinary
run (without `--compact-only`), expect 11 FITS files. In the names below:

```text
S = lvmsframe_median_stack_1.3.2_knox_gaia1over100
M = palacecorr_aijc_vnf_split_zodi_lsf_spline2d_solarblue
```

| Filename pattern | Count | Contents |
| --- | ---: | --- |
| `S_decomp_{sci,sky1,sky2}_M.fits` | 3 | Full decomposition for each role |
| `S_{sci,sky1,sky2}_meta_coef_M.fits` | 3 | Compact coefficients, LSF states and fit metadata |
| `S_meta_only.fits` | 1 | Input metadata table |
| `S_every10_decomp_{sci,sky1,sky2}_M.fits` | 3 | Every tenth row of each full decomposition |
| `S_every10.fits` | 1 | Every tenth row of the input median stack |

The braces denote three separate filenames. The original full median stack
stays at its input path. Use a new output directory for a different
calibration or method. This is decomposition only; it neither trains the MLP
nor writes sky-subtracted SFrames.

## 4. Build the context

```bash
python -m skysub context \
  --decomp-root /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/sky_decomposition_1.3.2_knox \
  --stem lvmsframe_median_stack_1.3.2_knox_gaia1over100
```

The context is the state of the upper atmosphere at the time and the line of sight of every exposure of the
stack, for each of the three telescopes:

| Part | Content | Source |
| --- | --- | --- |
| solar and geomagnetic activity | F10.7 (daily and 81-day mean), Kp | GFZ archive |
| ionosphere | vertical electron content, its gradients and rate of change, magnetic geometry at the pierce point | IONEX maps, IGRF |
| irregularities | ROTI near the line of sight, plasma-bubble probability | GNSS station-days, Swarm climatology |
| thermosphere | F-layer height and density, O2, O, N2 and temperature, winds, model [O I] 6300 and O I 7774 emission | IRI, NRLMSIS, HWM14 |
| corpus | all of the above joined with the line coefficients of the decomposition, one row per exposure | the tables and the decomposition |

The Moon, Sun and pointing geometry of an exposure is not part of this step; it comes from the exposure headers.

The command builds the tables that are missing for the stack and downloads the solar activity archive; `--force`
rebuilds all. Run it again when the stack gains exposures. This is the only step that
needs network access (IONEX maps, GNSS station-days) and the thermosphere models (`python -m
mlp_predictor.thermosphere build-hwm`, run once per machine from `skysub/`, needs gfortran). Every later step
reads the tables. With the tables of the stack already in the table directory (see below) this step is skipped.

## 5. Build the Science [O I] 6300 model

One command after the context (run on the local knox 1.3.2 decomposition, not on Utah):

```bash
python -m skysub oi-model \
  --decomp-root /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/sky_decomposition_1.3.2_knox \
  --stem lvmsframe_median_stack_1.3.2_knox_gaia1over100 \
  --out /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/oi6300_models
```

It reads the context tables of step 4 and stops when they are missing. It selects the
training exposures, validates on held-out nights and writes `<name>.pkl`, `<name>.json` and `<name>_cv.csv`.
Details:
[skysub/mlp_predictor/OI6300_MODEL.md](skysub/mlp_predictor/OI6300_MODEL.md).

### Exposures the model is trained on

The target is the [O I] 6300 measured on the Science spectrum, so the model is trained only on exposures where the
Science field adds no [O I] of its own at the atmospheric wavelength. The rules (knox 1.3.2 counts; thresholds in
`mlp_predictor/oi6300.py` and `oi6300_build.py`, saved in `<name>.json`):

| Set | Rule | Rows |
| --- | --- | ---: |
| clean | in each telescope: at least 10 fibres in the median, log10 EW([O I] 6300) > 1.2, the lines 6300, 7774, 8446 and 5199 between 0.1 and 10^4 R at zenith; no pointing at ra = dec = 0 | 10,426 of 18,640 |
| LMC+SMC | clean, Science field in the LMC or SMC: their own [O I] is redshifted off the atmospheric line | 1,121 |
| gas-poor | clean, outside the Clouds, Halpha(Science) - Halpha(SkyNear) < 2 R and abs(b) > 10 deg | 3,713 |
| training | LMC+SMC and gas-poor | 4,834 |

In fields with gas the Science line holds the emission of the field as well, so the accuracy of the model is
measured only on the training set. Step 2 of the model document gives the full table.

### Data directories of the ionospheric context

The context and the trained models are not in git. Three directories hold them:

| Variable | Default (under `skysub/`) | Content |
| --- | --- | --- |
| `LVMSKY_IONO_TABLES` | `sky_decomp/data/ionosphere` | context tables and corpus of each stack, solar activity archive, bubble calibration (20 MB for knox 1.3.2) |
| `LVMSKY_MODELS` | `models` | trained files: the ensemble `.pt` with its `.pt.corpus.json`, the [O I] 6300 model `.pkl` with its `.json` (the [O I] model is also looked for in `oi6300_models`) |
| `LVMSKY_IONEX_DIR` | `ionosphere_cache` | downloads: IONEX maps, GNSS station-days (`roti/`), Swarm bubble index (`swarm_ibi/`), the HWM14 build (`hwm14/`) |

```bash
export LVMSKY_IONO_TABLES=/path/to/ionosphere_tables
export LVMSKY_IONEX_DIR=/path/to/ionosphere_cache
```

Use one table directory per data set. Two stacks with the same exposures (knox 1.3.2 and 1.4.0-alpha) must not
share one: a lookup takes the first stored row of a time, so the tables of the other stack would be read. Set
`LVMSKY_IONO_TABLES` for `context`, `oi-model`, `train`, `check`, `single` and `batch` of that data set.

### Extinction convention of the sky medians

A stack built since 2026-12-01 has its SkyE / SkyW rows corrected at their own airmass (`SKYEXT = 'OWN'`; lvmdrp
uses the Science airmass for them). The convention travels with the files: `train` reads it from the stack and
saves it in the ensemble, `oi-model` records it in `<name>.json`, and `single` / `batch` bring the Sky rows of
each CFrame to the convention of the ensemble before the medians. Nothing is set by hand. The knox 1.3.2 stack
and its models are in the DRP convention and are applied as before.

Only the tables are needed to build the [O I] model, to train the network and to subtract the sky of exposures
that are in the stack: copy the table directory to the machine and set `LVMSKY_IONO_TABLES`. The download
directory is needed by the `context` step, by an exposure that is in no stored corpus (its context is then
computed), and by the plasma-bubble QA flag of such an exposure (`--no-bubble-qa` skips it); an exposure of the
tables takes the flag from their stored ROTI. `single` and `batch` also take it as
`--ionex-dir DIR`, so that the command line states every path of a run. The saved model (`<name>.pkl`) and the
ensemble (`.pt`) are plain files passed by path.

## 6. Train the sky-transfer network

```bash
export LVMCORE_DIR=/path/to/lvmcore
python -m skysub train \
  --decomp-root /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/sky_decomposition_1.3.2_knox \
  --stem lvmsframe_median_stack_1.3.2_knox_gaia1over100 \
  --output /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/models/mlp_ensemble_1.3.2_knox.pt
```

Write the ensemble into the model directory (`LVMSKY_MODELS`, see the data directories above) so that `check`
finds it.

It reads the decomposition and the context tables of step 4 and downloads nothing; a training row that is not in the tables stops the run. The network is the deployed
dual-encoder model with the ionospheric context as an input and three line heads ([O I] 6300/6364, O I 7774+8446,
[N I] 5199) that also read the ionospheric columns and the SkyNear / SkyFar scores of these lines; 10 seeds, 400
epochs. The configuration is in `skysub/mlp_predictor/train.py`.

- Rows: the exposures of the stack after the decomposition quality filters, without Science fields in the LMC and
  SMC; the split into training, validation and test rows is by Moon phase with a fixed seed. The run prints the
  counts (knox 1.3.2: 13,682 rows).
- Output: the ensemble `.pt` and `<file>.pt.corpus.json` (stack, row count, hash of the training rows, sizes and
  hashes of the input files).
- The Moon and zodiacal model cache of the stack is built beside the decomposition on first use (about half an
  hour on 8 cores); `python -m mlp_predictor.moon_model_cache PREFIX --n-workers 8` from `skysub/` builds it ahead.
- `--seeds 42 43 --epochs 2` gives a short run that checks the inputs.

The diagnostics of a trained ensemble stay in the notebook
`skysub/notebook_sky_interpolation_triplet_dual_encoder_group_mlp_split_zodi_module.ipynb`.

## 7. Subtract the sky

Before a large run, bring the external data of its CFrames in one step:

```bash
python -m skysub prepare-context --input-list cframes.txt --ionex-dir /path/to/ionosphere_cache --workers 8
```

It selects the CFrames as `batch` does (paths, `--input-list`, or `--redux-dir` with `--mjd`, `--expnum`,
`--tileid`, `--all-exposures`) and shows a progress bar for each part:

- GNSS station-days of every night, for the plasma-bubble QA flag: downloaded and reduced in `--workers` parallel
  processes into `roti/` of the download directory; days that are there are skipped. Without this step the first
  exposure of each night fetches them itself (about four minutes per night).
- The ionosphere, ROTI and thermosphere tables and the exposure columns of the corpus for the exposures that are
  in no stored table, written to the table directory under `--name` (default `exposures`) with the functions of
  the `context` step. `single` and `batch` read them as they read the tables of the stack. This part needs the
  thermosphere models (`pymsis`, `PyIRI`, HWM14), as `context` does; without them the GNSS part is still done and
  the command reports how many exposures are left.

`--positions-from-drpall` reads the time and the pointings of the exposures from the drpall catalogue instead of
the CFrame headers, so the step runs where the CFrames are not (for example on a machine with the thermosphere
models), with the same selection as `batch`:

```bash
python -m skysub prepare-context --drpall /path/drpall-1.4.0-alpha.fits --redux-dir /path/redux/1.4.0-alpha \
  --all-exposures --positions-from-drpall --name exposures_1.4.0-alpha --ionex-dir /path/to/ionosphere_cache
```

`--dry-run` only counts: exposures in the stored tables, exposures that need their context, UT days of GNSS data
that are missing. An exposure is recognized as the subtraction recognizes it: by the time of `OBSTIME` and the
altitude and azimuth of the three telescopes. Two cases cannot be stored: a telescope below 5 degrees (wrong
coordinates in the header), and a time that is already stored with other pointings. Each such exposure is
printed with its number and the reason, as is each unreadable CFrame, and the step goes on. `batch` computes the
context of such an exposure itself; if that fails, the exposure is recorded as failed in the batch log and the
other exposures continue. A rerun under the same `--name` adds rows. The thermosphere values of an exposure follow
from its own time and pointing (IRI takes the F10.7 of the exposure itself), so they do not depend on which
exposures of its UT day are computed together.

The [O I] 6300 model with the night field gives a value only for exposures of its own corpus; the others get the
[O I] 6300 model without the night field of the same stack (below), which needs the context of this step.

```bash
python -m skysub single /path/lvmCFrame-00047284.fits --gaia-dir /path/gaia/fibers
python -m skysub batch --mjd 60955 --cpus 8
```

`single` and `batch` take the trained files from the standard locations: the ensemble is the only `.pt` of the
model directory, and the two [O I] 6300 models are those built on the stack of that ensemble in its sky-extinction
convention (record `<name>.json`: `stem`, `sky_extinction`; model directory, then `skysub/oi6300_models`): the
night-field model (`sky_field` true) and the no-field model (`sky_field` false, built with `--no-sky-field`).
Using them is the default; `--no-oi-model` leaves both out, and a model is left out when no such file exists.
`--ml-model-file FILE.pt`, `--oi-model FILE.pkl` and `--oi-model-no-field FILE.pkl` give the files explicitly;
they are needed when the model directory holds several ensembles or several models of one kind. The command
prints the three files it uses. `python -m skysub.sky_subtraction` (the in-fiber method) still takes the files as
options only. `--name-tag TAG` names the final files `lvmSFrame-TAG-<exposure>.fits` (e.g. `--name-tag skyml-block-oi` for
the run with the [O I] 6300 models); the default is `skyml-block`. Any TAG is accepted; an existing file is
never replaced unless `--on-existing overwrite` is given.

Per exposure the [O I] 6300 coefficient comes from the first source that gives a value: the night-field model (an
exposure of its corpus), then the no-field model (any exposure with a valid SkyNear [O I] 6300 and its context),
then the ensemble. A model of the other sky-extinction convention than the ensemble's gives no value, and the
no-field slot refuses a night-field model. The model's value replaces the ensemble coefficient of the line; the
product records the source (`OI63SRC` = `oi-model`, `oi-model-nofield` or `skyml`) and the model file (`OI63MOD`).

## Check the files

```bash
python -m skysub check \
  --decomp-root /uufs/chpc.utah.edu/common/home/sdss/sdsswork/users/u6058164/sky_decomposition_1.3.2_knox \
  --stem lvmsframe_median_stack_1.3.2_knox_gaia1over100
```

It builds, downloads and changes nothing. For each stage it prints one status and, when something is to be done,
the command:

| Status | Meaning |
| --- | --- |
| `ok` | the files exist and match the files they were built from |
| `MISSING` | a file is not there |
| `STALE` | the file was built from other files than the present ones of the stage before it; rebuild it |
| `note` | usable, with a remark |

What is compared:

- medians and decomposition: the files exist; the decomposition is not older than the stack;
- context: the four tables, the solar activity archive and the bubble calibration exist; each table is not older
  than the files it is built from; the archive reaches the last exposure of the stack. If a table is missing, the
  report says what the build downloads and whether HWM14 is built;
- [O I] 6300 model: the sizes and hashes of the input files recorded in `<name>.json` against the present files;
- ensemble: the input files recorded in `<file>.pt.corpus.json` against the present files. An ensemble trained
  before these records existed is compared by file times only.

The ensemble and the [O I] 6300 model are taken from the model directory (`LVMSKY_MODELS`), where a model belongs
to the stack when its record names the stem; `--ml-model-file` and `--oi-model` check given files instead. The
exit code is 1 when a stage is `MISSING` or `STALE`.

## Sky Subtraction interface compatibility

The shared-LSF change preserves the public `run(...)` signatures of
`skysub.sky_subtraction.pipeline` and `skysub.sky_subtraction_block.pipeline`.
The Sky Subtraction command-line entry points and options are unchanged; `--oi-model` and the `oi-model` step were added later (2026-11-28). Since 2026-11-29 the block commands `single` and `batch` use the ensemble and the [O I] 6300 model of the standard locations when the options are not given.
Internal LSF loading and averaging moved into `sky_decomp.lsf_reference`;
Sky Subtraction retains its existing CSV reference behavior.

See [CHANGELOG.md](CHANGELOG.md) for implementation and validation details.
