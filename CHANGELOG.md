# Changelog

## Unreleased

### Fixed

- Context lookup, OH correction mask and reuse of saved preparations (2026-12-22):
  - Context tables: a stored exposure is accepted by the angle on the sky of each telescope, not by altitude alone
    (`iono_corpus.exposure_columns`, plasma-bubble QA).
  - The Halpha velocity behind the OH correction mask uses a usable sky arm when the near one failed. The sky of such
    exposures changes (near arm failed in 33 of the 17992 exposures of the 1.4.0-alpha stack); all others keep theirs.
  - A saved preparation is used only when `--reuse-state` or `--reuse-state-dir` names it. One beside the output, maybe
    from another model, was picked up silently.
  - `oi6300_build.scores` gives None for an empty group instead of failing before the model is saved.
  - `mlp_predictor.train` writes `<model>.pt.split.csv`: the part (train, val, test) of each training exposure. The
    corpus column `in_training_set` and `--training-triplet` are gone; existing corpus files keep the column.
  - Tests: the Moon/Zodi reference is compared at the site it was computed for; the sparse Gram test compares spectra
    and allows for the error of unconstrained coefficients.

### Added

- Block LSF from Gaia-contaminated Sky fibers (2026-12-17). The block method no longer takes the preparation's
  Gaia-clean Sky selection. It classifies the eligible Sky fibers of the usable arms by Gaia G flux / observed
  G flux: clean ≤ 1/100, contaminated 1/100-1/5, excluded > 1/5.
  - A contaminated fiber is fitted with its telescope median model: Moon, Zodi and diffuse fixed, sky lines
    refitted, plus a nonnegative cubic B-spline star term (500 Å knots). The star term is subtracted in the
    block fit.
  - Fiber fits and block fits iterate until the Sky FWHM changes by less than 1%; two fits sufficed on the
    exposures tested.
  - The coverage gate now accepts a used fiber among the 3 outermost Sky fibers at each slit end, instead of
    requiring the fiber at the end. Edge and gap scales now use the usable arms only.
  - A new FWHM guard replaces a block whose FWHM deviates by more than 50% from the median LSF of a fiber's
    telescope type.
  - The median FWHM ratio and its largest deviation per spectrograph, channel and telescope type go to
    `BLOCK_LSF_META` and the primary header (`FWM*` / `FWX*`), with the fiber counts (`SKYNCLN` / `SKYNCON` /
    `SKYNEXC`) and the iteration (`BLKFITS`, `BLKCONV`).

  Results:
  - Exposure 43992 (28 contaminated Sky fibers) fell back to the Science-median LSF in all six blocks; now all
    six are fitted. The Z sky-line core residual of the Science fibers drops from 2.9% to 2.3% of the line flux.
  - On 14414 and 7855 the block FWHM is unchanged to 0.1% (at most 1.3%), and so are the residuals.
  - The package reproduces the study driver exactly on 43992 and 14414.

  Study: `skysub/experiments_block_lsf_contaminated_v1/`.

- `single` / `batch --name-tag TAG` (2026-12-17): final files `lvmSFrame-TAG-<exposure>.fits` (e.g.
  `skyml-block-oi` for the 1.4.0-alpha run with the [O I] 6300 models); default `skyml-block`, the name used so
  far. Any TAG is accepted: an existing file is never replaced unless `--on-existing overwrite` is given. A given
  `--output` no longer has to start with `lvmSFrame-skyml-block-`; it only may not be the input.
- IONEX UQRG maps fall back to the ESA GSSC mirror (`ftp://gssc.esa.int/gnss/products/ionex/`) when the UPC
  server does not answer (2026-12-17); its files are byte-identical to UPC's for the two days compared. With it
  the context of the last 33 1.4.0-alpha drpall exposures (nights 60316, 60350, 61203) was built.
- Plasma-bubble QA from the context tables (2026-12-17). An exposure of the tables in `LVMSKY_IONO_TABLES`
  (same time, three pointings within 0.05 deg) takes `BUBBLE` and `ROTISCI` / `ROTISKE` / `ROTISKW` from their
  stored per-telescope ROTI, so a machine with the tables needs no `roti/` station-day cache for the flag. The
  stored ROTI uses the field-aligned distance (the ROTI input of the models); the station-day path keeps the
  isotropic 200 km. On 150 random 1.4.0-alpha rows the two give the same flag for 121; of the other 29, 23 are
  unknown (-1) from the station days and 0 from the tables (the aligned search finds rays), and 6 are 1 from the
  tables and 0 from the station days. `SKYML_META.plasma_bubble.source` records `context-table` or
  `station-days`.
- [O I] 6300 fallback to the no-field model in SkyML (2026-12-16). The night-field model gives no value for an
  exposure outside the corpus of its stack (about 3,600 of the 21,599 1.4.0-alpha drpall exposures). `single`
  and `batch` now take a second model, `--oi-model-no-field FILE.pkl` (built with `oi-model --no-sky-field`), and
  use it where the first gives no value; where neither does, the ensemble coefficient stays as before. Without the
  options, `mlp_predictor.check.default_models` picks both from the model directory and `skysub/oi6300_models`:
  the models whose record names the stack (`stem`) and the sky-extinction convention (`sky_extinction`) of the
  ensemble, `sky_field` true and false, default variant first. `--no-oi-model` turns both off; the command prints
  the files. A model of the other convention gives no value, and the no-field slot refuses a night-field model.
  The product records `OI63SRC` = `oi-model` / `oi-model-nofield` / `skyml` (before: `model` / `ml`), the new
  `OI63MOD` (file of the model used) and `SKYML_META.oi6300.source` / `.tried`. The block fingerprint includes
  the no-field model file, so products made before with the default models no longer match it under
  `--on-existing skip`. The in-fiber entry `python -m skysub.sky_subtraction` has the same option.
- `prepare-context --positions-from-drpall` (2026-12-16): the time and the RA/Dec of the Science, SkyE and SkyW
  telescopes are read from the drpall columns `obstime`, `sci_ra` ... `skyw_dec` instead of the CFrame headers,
  so the context of every exposure of a catalogue can be built on a machine without the CFrames (here: the
  laptop, which has the thermosphere models the server lacks). The exposures are those `batch --all-exposures`
  selects from the same catalogue, whose CFrame path is the canonical `lvmCFrame-NNNNNNNN.fits`, so the
  `_1.3.2` copies of the 1.4.0-alpha tree are never involved. Check: the drpall values equal the header values
  (`OBSTIME`, `SCIRA` ... `SKYWDEC`) exactly for 23 SFrames of 1.4.0-alpha and 6 CFrames of 1.3.2; a test
  compares the pointings of both sources.

### Fixed

- LVM site and exposure-number lookup of the context tables (2026-12-18).
  - Site: `mlp_predictor.data._lco_earth_location` read astropy's site registry (`EarthLocation.of_site`) and,
    when that failed, silently used other coordinates. The pipeline held five different LCO positions. All now use
    the LVM site of `lvmdrp.core.constants` (29.0146 S, 70.6926 W, 2380 m): `ionosphere.LCO_*` (alt/az, pierce
    points, bubble QA) and `sky_decomp.moon_zodi_model.LCO`. A test checks both against lvmdrp. The new site moves
    telescope alt/az by at most 0.014 deg from the astropy registry site.
  - Lookup: `ionosphere.context_from_tables` took a row by obstime and required all three arms' alt/az within
    0.001 deg. It now takes the row by exposure number (`expnum` from the corpus table next to each context
    table), or by obstime where no number is given, and requires each arm's direction within 0.1 deg on the sky. A
    stand-in sky arm (degrees away) still finds no row. SkyML passes the exposure number through
    `inference.build_triplet_from_pointings(expnum=...)`; `prepare-context` classifies by it.
  - Cause: on Utah, with 60 parallel processes, the registry read failed for 1582 of 21599 exposures; their alt/az
    moved by 0.01-0.5 deg, the lookup missed, and the computation of the context stopped on the missing `pymsis`.
    With this change 1671 of the 1672 failed exposures of that run find their row (8975 is not in the tables).
  - The stored context values were computed for the registry site; they are kept.

- Own-airmass sky medians carried through training and SkyML (2026-12-10). Stacks built since 2026-12-01 have
  their SkyE / SkyW rows at the extinction correction of their own airmass (`SKYEXT = 'OWN'`); the CFrames still
  have them at the Science airmass. Two places assumed the old convention:
  - Training normalisation (`mlp_predictor.data.fit_effective_extinction`, `resolve_coef_extinction_k`,
    `wavelengths.resolve_wavelengths_and_extinction`). The geometry scale divides the airglow coefficients of
    each telescope by V 10^(-0.4 k_use (X - 1)) with its own airmass. With DRP-convention medians `k_use` is the
    airglow extinction `k_eff`, fitted from the SkyNear / SkyFar pairs and clipped to [0, k]. With own-airmass
    medians the pair slope is `k_eff - k` and what is left to remove is `k_eff - k`: the fit adds `k` back, so its
    table still reports `k_eff`, and the stored exponent is `k_eff - k`, in [-k, 0]. Without this the negative
    slopes were clipped to 0 and the stellar correction stayed in every coefficient with its own airmass. The
    convention is read from `SKYEXT` of the stack and saved in the ensemble as `sky_extinction` (`'own'` or
    `'drp'`; files without the key are `'drp'`).
  - SkyML application (`sky_subtraction.io.read_cframe`, `sky_row_factors`). For an ensemble with
    `sky_extinction = 'own'` the SkyE / SkyW rows of the CFrame are multiplied by 10^(0.4 k (X_own - X_sci)) and
    IVAR divided by its square, with `lvm_medians.stack.sky_extinction_factors`, the function `build-medians`
    uses (same DRPVER lists, same warning for an unlisted version). Medians, the block LSF fit on Sky fibers,
    the residual transfer and the reconstruction all read these rows. Science rows are unchanged. The product
    records the convention as `SKYEXT` (`OWN` / `DRP`) in the primary header and in `SKYML_META`; its FLUX and
    IVAR of the SkyE / SkyW rows are in that convention. An ensemble of the DRP convention (the deployed knox
    ensemble) gives the same product as before. The [O I] 6300 model records the convention of its stack and is
    not applied to medians of the other one.
  - Checks. Synthetic triplet with a known airglow extinction: both conventions return it and leave no airmass
    slope in the Science / sky ratio; the old rule on own-airmass medians leaves the predicted slope
    (`sky_decomp/tests/test_train.py`). Common exposures of the knox 1.3.2 and 1.4.0-alpha decompositions: the
    SkyNear / SkyFar ratio of the OH coefficients changed by 10^(0.4 k (X_near - X_far)) (slope in units of
    0.4 k: median 1.00 for the strongest third of the coefficients). CFrames 42157, 19943 and 14414 against
    their stack rows: the all-fiber median of each sky telescope over the stack row is 1.000-1.001 in the blue
    with `'own'` and 0.85-1.13 with `'drp'`. No ensemble of the new convention is trained yet, so the full
    subtraction has not been run with it.
  - Context tables of two stacks that share exposures must not share one table directory: the lookups take the
    first row of a time, so the tables of the earlier stack would be read. The 1.4.0-alpha tables are in their
    own directory (`LVMSKY_IONO_TABLES`).
- Medians scan (2026-12-09): `scan --sframes-root` now lists only canonical `lvmSFrame-NNNNNNNN.fits[.gz]` names.
  The 1.4.0-alpha tree keeps 1.3.2 copies next to the new files as `lvmSFrame-NNNNNNNN_1.3.2.fits`. The old
  `lvmSFrame-*.fits` match took both: 44,140 paths for 22,476 exposures, and a stack with most exposures twice.
  Other `lvmSFrame-*` names are skipped and reported as `ignored_names` / `ignored_example` in the result, and as a
  warning in the run log.
- Medians (2026-12-01): SkyE / SkyW fiber rows are now extinction-corrected with their own airmass. lvmdrp
  `apply_fluxcal` (1.3.2 and main) multiplies every FLUX / SKY fiber row by 10^(0.4 k X_sci); only the separate
  SKY_EAST / SKY_WEST model extensions use `SKYEAM` / `SKYWAM`. `build-medians` (median and faint-fiber modes)
  multiplies sky rows by 10^(0.4 k (X_own - X_sci)), k from the DRP curve (lvmcore `etc/lco_extinction.txt`, bundled
  in `lvm_medians/data`), before the medians; IVAR is scaled to match. The DRP telluric division is not changed:
  for FLUXCAL MOD it is made with X_sci on every row, and the decomposition undoes it with `sci_airmass`
  (`drp_transmission`). New stacks carry `SKYEXT = 'OWN'` in the primary header. The correction is a marked
  DRP-bug workaround tied to DRPVER (`lvm_medians.stack.DRP_SKY_AIRMASS_BUG`: tags 1.0.0-1.3.2, checked in the
  lvmdrp source, and `knox`); an unlisted DRPVER is corrected as a buggy one (lvmdrp main still has the bug) with a
  warning that cannot be silenced: printed to stderr, written to the run log, returned as `unverified_drpver` and
  stored as `SKYEXTW` in the stack header. A version listed in `DRP_SKY_AIRMASS_FIXED` is used without
  correction. On the three local knox SFrames the CLI stack equals the
  median of the observed FLUX + SKY of the same fibers times the factor to 2.4e-7 (SkyE of exposure 5467,
  Delta X = -0.37: factor 0.873 at 3700-4000 A). Check on lvmCFrame-00015361 (FLUXCAL SCI, X_sci 1.439, SkyE 1.554,
  SkyW 1.473): the ratio of the median FLUX of the sky fibers to SKY_EAST / SKY_WEST on the same rows fits
  Delta X = 0.113 / 0.036 (header 0.116 / 0.035); after the correction the ratio is flat, 1.005-1.012 over
  3700-9700 A for SkyE (before 0.971-1.012). SkyML (`sky_subtraction/io.py`) and the ML normalisation still use
  the DRP convention, matching the deployed models.

### Added

- Command `gnss-archive` (2026-12-08): `python -m skysub gnss-archive plan | run | status | serve | retry-failed`
  (package `skysub/gnss_archive`, stdlib + curl) downloads the raw GNSS data of the 43 stations of
  `experiments_gnss_rays_v1`, plus the merged broadcast nav and WHU OSB, for UT days N and N+1 of every corpus night.
  The full corpus plan is 869 nights, 957 UT days and 43,065 files, about 68 GB. Files are stored as served, with
  the v1 names, in `--root`. Already cached files (also from `--reuse` caches) and `missing.txt` entries are taken
  over without a download. State lives in `ROOT/archive.sqlite`. Every file goes through `.part` and an atomic
  rename, and a stopped run resumes with HTTP Range / FTP REST. 404, FTP 550 and RAMSAC 403 are recorded as
  missing; other errors are retried with backoff, then marked failed. Each host gets 1-2 streams and >= 1 s between
  requests. A local web monitor (`http://127.0.0.1:8787`, from `run` or `serve`) shows progress bars, hosts, a
  station table, a UT-day calendar and errors. Server use and `ssh -L` are described in
  `skysub/gnss_archive/README.md`. Pilot: nights 60603-60604 (UT 2024-10-20 ... 22), run, killed with `kill`, and
  resumed.

- Command `prepare-context` (2026-11-30): the external data of the CFrames that will be sky-subtracted is
  brought in one step before `single` / `batch`. It selects the CFrames as `batch` does and, with a progress bar,
  (1) downloads and reduces the GNSS station-days of every night in parallel processes (plasma-bubble QA flag;
  cached days are skipped) and (2) builds the ionosphere, ROTI and thermosphere tables and the exposure columns of
  the corpus for the exposures that are in no stored table, writing them to the table directory under `--name`.
  The subtraction then reads them as it reads the tables of a stack. `--dry-run` only counts what is missing.
  `single` and `batch` are unchanged: without the step they still fetch and compute what they need. The table
  builders gained row functions shared with the `context` step (`ionosphere.context_table`,
  `roti.context_rows`, `thermosphere.context_rows`, `iono_corpus.exposure_table`); the knox corpus rebuilt with
  them equals the stored one in all 146 data columns.

- `--ionex-dir DIR` of `single` and `batch` (2026-11-30): the directory of the downloads (GNSS station-days
  of the plasma-bubble QA; IONEX maps and the HWM14 build for an exposure that is in no stored corpus) can be
  given on the command line instead of the environment variable `LVMSKY_IONEX_DIR`, so that a command states
  every path of a run. Without the option the variable and its default are used as before. The option does
  not change the sky and is not part of the product fingerprint.

- Block command `train`: the sky-transfer ensemble is trained from the command line (2026-11-29). New module
  `mlp_predictor.train` with the steps of the notebook of `experiments_skyml_oi_context_v1`, variant C (deployed
  network, ionospheric context as an input, three line heads with direct inputs): load and filter the rows, add
  the context, fit the compressors, train the seeds, save the ensemble and `<file>.pt.corpus.json`. Its
  configuration equals the notebook's (compared key by key). It reads the ionospheric context from the tables
  only and stops when a training row is not in them. `SKY_SUBTRACTION_PROCEDURE.md` has a table of the stages
  with the files each reads and writes, and the rules that select the training exposures of the [O I] 6300 model.

- `single` and `batch` use the trained files of the standard locations (2026-11-29). Without `--ml-model-file`
  the ensemble is the only `.pt` of the model directory (`LVMSKY_MODELS`, default `skysub/models`); without
  `--oi-model` the [O I] 6300 model is the one built on the stack of that ensemble (model directory, then
  `skysub/oi6300_models`; the default variant when there are several). Using the [O I] 6300 model is now the
  default of these two commands: it is left out with the new `--no-oi-model` or when no file exists. Before,
  the ensemble was required and the [O I] model was used only when given. The legacy entry point and
  `skysub.sky_subtraction` are unchanged. The command prints the files it uses.

- `oi-model` no longer builds the context (2026-11-29). It reads the corpus of the stack from the table directory
  and stops with a message naming the `context` step when it is missing; `--rebuild-context` and `--workers` are
  removed.

- Command `check` (2026-11-29): `python -m skysub check --decomp-root DIR --stem STEM` (module
  `mlp_predictor.check`) reports for every stage of a stack whether its files exist, whether they were built from
  the present files of the stage before, and which command to run; it builds and downloads nothing and exits
  with 1 when a stage is missing or stale. The [O I] 6300 model is compared through the input-file hashes of its
  `.json`; `train` now writes the same record into `<file>.pt.corpus.json`. New model directory `LVMSKY_MODELS`
  (default `skysub/models`) is where `check` looks for the ensemble and the [O I] model of the stack when no file
  is given. On knox 1.3.2 with ensemble C given: every stage `ok`.

- One command line for every stage: `python -m skysub COMMAND` (2026-11-29). New `skysub/__main__.py` runs the
  block command line, which gains `medians` (forwards to `lvm_medians`) and `decompose` (forwards to
  `decompose_parallel`) beside `context`, `oi-model`, `train`, `single` and `batch`. The module paths of each
  stage still work.

- Solar activity belongs to the context step (2026-11-29). The GFZ archive of F10.7 and Kp is stored in the table
  directory (`solar_activity/`) and downloaded only by `context` (when a table is built, with `--force`, or when
  the file is missing). Every other step reads the stored file; before, any step downloaded it into
  `solar_activity_cache/` of the working directory when the file was missing or older than 7 days. A missing
  file, or an exposure later than the end of the archive, is now an error that names the `context` step. The
  `context` help and the procedure list what the context holds.

### Changed

- Thermosphere context: IRI takes the F10.7 of the exposure itself (2026-11-30). `thermosphere.features` gave
  IRI the median F10.7 of the rows of a UT day computed together, so the IRI columns of an exposure (`hmf2`,
  `log10_nmf2`, `b_bot`, `log10_tec_scale`, `log10_model6300`, `h6300`, `log10_model7774`) depended on which
  other exposures were in the call. IRI now gets the previous-day F10.7 at the exposure time, clipped to
  60-300 sfu, the value NRLMSIS already gets; one IRI call per exposure. The knox thermosphere table and corpus
  were rebuilt with `python -m skysub context` (26 min): against the former table the Science-arm `hmf2`
  changes by 0.11 km (median), 1.0 km (95%), 8 km (max) and `log10_model6300` by 0.001 / 0.021 / 0.045 dex.
  The [O I] 6300 model and the ensemble built on the former table must be rebuilt.

- No Gaia archive status page in the output (2026-11-30). `lvmdrp` imports `astroquery.gaia`, whose module-level
  client downloads the status page of the ESA Gaia archive and prints it; while the archive is closed for DR4
  this is a 200 kB HTML page per process. `skysub/sky_decomp/__init__.py` now loads that module first with the
  request refused and its output dropped, so no command contacts the ESA archive at import. The Gaia fiber
  queries of the pipeline (ARI TAP) do not use this client and are unchanged.

- Block method: a Sky fiber is rendered with its own survey B LSF (2026-11-30).
  The SKY row of a usable SkyE / SkyW fiber is the telescope median decomposition rendered with the block R/Z
  surface at the fiber and, now, the survey B LSF of that fiber from the bundled calibration, as for a Science
  fiber; before, B was the telescope median LSF. No extension is added:
  `SkyBlockReconstructor.global_state` reads the same calibration, and a product without
  `block_settings.sky_fiber_blue_lsf` is reconstructed with the median B LSF as before. Exposure 47284:
  Science SKY and the R/Z SKY of the 117 Sky fibers are unchanged; Sky-fiber residual rms within 6 A of
  [O I] 5577 is 0.69 of the former value, 0.994 over the whole B channel.
- SkyML reads the ionospheric context of a corpus exposure from the stored corpus (2026-11-29).
  `iono_corpus.exposure_columns` returns the stored row of an exposure found in a corpus of the table directory
  (time within 1e-7 d, the three pointings within 0.05 deg) and computes only the others (`compute_columns`, the
  former body). Applying the [O I] 6300 model to corpus exposures therefore needs no download cache and no HWM14,
  and uses the values the model was built on: computed values differ from the stored ones by up to 1-2% in the
  thermosphere columns (300 knox exposures). Exposure 47284 through block `single` with an empty
  `LVMSKY_IONEX_DIR` and `--no-bubble-qa`: model applied, `ATOM_Or` 145.3514 (145.3509 with computed context),
  nothing downloaded. New block command `context` (the build of the tables as its own step, forwarding to
  `mlp_predictor.iono_corpus`). Test: `test_iono_corpus.py::test_exposure_of_a_stored_corpus_is_read_and_another_one_is_computed`.

- Ionospheric context tables can live outside the checkout (2026-11-29). `mlp_predictor.ionosphere.CONTEXT_TABLE_DIR`
  (context tables and corpus of each stack, bubble calibration; not in git) is taken from the environment variable
  `LVMSKY_IONO_TABLES` when set, as the download cache already is from `LVMSKY_IONEX_DIR`; the default locations are
  unchanged. `iono_corpus.build_context` prints both directories. `iono_corpus` no longer has a default stack on a
  local path: `--decomp-root` and `--stem` are required to build, and `build()` takes them as arguments.
  `SKY_SUBTRACTION_PROCEDURE.md` describes the two directories and calls the decomposition as a module.

- Sky-transfer network: line heads with direct inputs (2026-11-28). Two options of
  `mlp_predictor.model.DualEncoderGroupHeadMLPCompressed`, off by default, plumbed through `trainer` and
  `serialization`: `iono_head_groups` (trunk-head groups whose heads also read the `iono_*` context columns of the
  three telescopes) and `iono_head_scores` (groups whose SkyNear / SkyFar scores those heads read as well). Saved
  ensembles load unchanged. Together with `data.split_ionospheric_group` and a per-group `head_dim` they give
  variant C of `experiments_skyml_oi_context_v1`: the deployed network with the ionospheric context as an input
  and three line heads ([O I] 6300/6364 64, O I 7774+8446 96, [N I] 5199 32; `group_weight_overrides` 0.125,
  0.25*sqrt(2), 0.125), both options set to the three groups. Held-out clean rows against the deployed ensemble:
  O I 7774 0.0203 -> 0.0153 dex, 8446 0.0205 -> 0.0146, other components within the noise. No ensemble is
  shipped; an ensemble trained this way runs through `sky_subtraction_block` unchanged (exposure 14771 reproduces
  the experiment's product exactly).

- Block `single`, `batch` and the legacy entry point accept `--no-bubble-qa` (2026-11-28). The plasma-bubble QA
  flag ran in every block run with no way to turn it off, and offline each uncached GNSS request waits for its
  timeout. The switch reaches `sky_subtraction.pipeline.run(bubble_qa=...)`, gives `BUBBLE = -1`, leaves the sky
  unchanged and enters the product fingerprint only when given. Checked on exposure 47284.

- O I integration review (2026-11-28): offline exposure context now passes `download=False` through to IONEX;
  replacing `ATOM_Or` without a valid test-night scatter records an unknown uncertainty rather than the old
  MLP spread; standard block `single` records unavailable CPU affinity on macOS without crashing. Added
  regression checks for these paths and coefficient replacement/fallback. Product code hashes now include
  the ionosphere, thermosphere, bubble-prior and ROTI implementations.

- SkyML reads the dedicated Science [O I] 6300 model, and the model is rebuilt by one command.
  - `mlp_predictor.oi6300_build` now starts from the decomposed median stack: it builds what is missing of the
    ionospheric context (`iono_corpus.build_context`: IONEX map table, GNSS station-days and ROTI table,
    thermosphere table, corpus; a rebuilt file forces the ones after it, `--rebuild-context` rebuilds all), then
    selects the rows, validates by nights and saves the model. Without options it builds the default model
    (`--sci-lines` defaults to `oh o2 5577 7774 8446`, the night field is on; `--no-sky-field` and `--sci-lines`
    without values give the other variants). The same command is `python -m skysub.sky_subtraction_block.cli
    oi-model`. `iono_corpus.build` reads the three tables of its own stem instead of the merged tables of every
    stem; the rebuilt knox corpus equals the stored one in all 146 data columns (`in_training_set` aside).
  - A saved model holds `corpus`: for every corpus exposure the night field and the model's prediction, the
    test-night prediction for the rows it was trained on (`OI6300Model.corpus_row`, `corpus_coefficient`).
  - `mlp_predictor.oi6300_exposure` (new) applies a saved model to single exposures: it builds the input table from
    the three median decompositions, the observing context and `iono_corpus.exposure_columns` (the corpus columns
    computed for any exposure). On 360 knox exposures it gives the prediction of the build table within 1e-4 dex for
    95% of them (largest difference 0.0015 dex). A night-field model gives no value outside its corpus.
  - SkyML and the block: `--oi-model FILE` (`pipeline.run(oi_model=...)`). The model runs after the median fits; its
    `ATOM_Or` replaces the ensemble coefficient (uncertainty: the model's test-night scatter), and the ensemble
    coefficient is kept, with the reason recorded, when the model gives no value. New keywords `OI63SRC`, `OI63R`
    and `SKYML_META.oi6300` (`FITS_STRUCTURE.md`). The block fingerprint includes the model file only when the
    option is given. Checked on exposure 47284 (DRP 1.3.2): no-field model 138.2 and night-field model 145.4
    against the ensemble's 143.8 and the Science median's own 147.4; the no-field value agrees with the corpus
    prediction of that exposure within 0.0004 dex.
  - Sky-transfer ensemble inputs: `data.augment_ionospheric_context` appends the ionospheric context the model reads
    and, with `oi_model`, the columns `iono_sqrt_oi6300_model` and `iono_oi6300_model_avail`
    (`data.OI6300_MODEL_NAMES`); `inference.predict_sky_from_minimal_inputs(oi6300_coef=...)` builds them for an
    exposure. No ensemble has been trained with them yet.
  - The default and the no-field models were rebuilt with the new command; their test-night scores are unchanged
    (0.0055 and 0.0062 dex). The other four saved models have no `corpus` table.
  - Not done: the ionospheric context of a new stack was not built from scratch in one run (on knox the tables
    existed). The later integration review fixed the macOS affinity-reporting failure and ran standard
    `skysub.sky_subtraction_block.cli single` successfully on exposure 47284 with the night-field model.

- `mlp_predictor.sky_field` (new) and `OI6300Model(sky_field=True)`: optional inputs from a night-long field of the
  zenith [O I] 6300 measured by SkyNear and SkyFar (Gaussian process over all exposures of the night, read at the
  Science and SkyNear pierce points; 4 field inputs plus the number of samples within 1 h). Ported from
  `experiments_external_data_v1/WP8_lvm_internal/skyfield.py`; the new module reproduces its values to 3e-5 dex
  (one gradient to 7e-4 in the worst row) when given its kernel parameters. The kernel parameters are learned from
  the sky telescopes of the corpus at build time (`sky_field.fit`, 80 random nights) and stored on the model as
  `field_hyper` and in its JSON, so a rebuild on another DRP version learns them again.
  Post-processing only: the field uses later exposures of the night. Default off; saved models load unchanged.
  `oi6300_build --sky-field` builds the inputs. Three more models in `skysub/oi6300_models/` (`*_field_ens5`),
  test nights, 4,834 rows: no Science lines 0.0083 -> 0.0073 dex; OH, O2, 5577, 7774, 8446 0.0062 -> 0.0056; plus
  5199 0.0056 -> 0.0051 (0.0072, 0.0056, 0.0051 with the experiment's parameters). The default model is now OH, O2, 5577, 7774, 8446 with the night field (`oi6300_model_oh_o2_5577_7774_8446_field_ens5`); the description is rewritten around it. Test added
  (`sky_decomp/tests/test_oi6300.py`, 8 pass).
- Science [O I] 6300 model, second review before the first commit (against the independent review in the Obsidian
  note `OI 6300 Uncommitted Review 2026-11-27`); all six models rebuilt. Fixes: exposures with a pointing at
  ra = dec = 0 no longer give samples to the night field; a missing ROTI stays missing (it was read as 0.005
  TECU/min); a sky telescope of zero weight is no longer read by the base (a missing SkyFar line gave NaN at
  `a = 1`); the cross-validation learns the OH groups, the kernel parameters of the night field and the input
  ranges inside each run from the other nights only; `sky_field.fit` picks nights by usable exposures, records
  nights, samples, likelihood and convergence, and treats overflowing parameters as a rejected point; `build_table`
  compares every corpus line with the coefficient files, rejects repeated exposure numbers, and checks the rows and
  grid of the decomposition files through residual + best fit = stack flux; repeated `sci_lines`, a non-positive
  guard or ensemble size and too few nights are rejected before the fit; `iono_corpus._match` takes the nearer of
  the two neighbours (a time 5e-8 d above an entry was not matched). New: `OI6300Model.lines_used`, `quality`,
  `INPUTS_VERSION` (`load` refuses a model built for other inputs: models saved before this entry must be rebuilt);
  each build also writes `<name>_cv.csv` (test-night prediction of every training row) and records input files
  with checksums, git commit, module checksums, settings and package versions in `<name>.json`. Test-night sigma
  after the rebuild [dex]: default (Science lines + night field) 0.0055 (was 0.0056), + [N I] 5199 0.0051 (0.0051),
  Science lines without field 0.0062 (0.0062), + 5199 0.0056 (0.0056), field without Science lines 0.0071 (0.0073),
  neither 0.0083 (0.0083). `OI6300_MODEL.md` rewritten as a step-by-step description of the data selection and the
  build. The corpus label of `h6300` is corrected to the emission-weighted mean height (values unchanged).
- `OI6300Model.predict`: a guarded Science line that is missing for an exposure is now handled like a line above
  the guard, with the model trained without it; before, it was passed to the full model as a missing value. No
  retraining: saved models pick the rule up on load. On the knox 1.3.2 corpus no clean row has a missing guarded
  line, so predictions on the 10,426 clean rows are bit-identical and the test-night scores stand; 1,523 of 18,640
  rows change (1,969 with [N I] 5199), median 0.002 dex, maximum 0.02-0.03 dex.
- `mlp_predictor.oi6300_build` (new): one module that rebuilds the Science [O I] 6300 model from a decomposed median
  stack: `python -m mlp_predictor.oi6300_build --decomp-root ROOT --stem STEM --out oi6300_models --sci-lines oh o2
  5577 7774 8446`. Steps are separate functions (`build_table`, `row_sets`, `control_lines`, `cross_validate`,
  `scores`); it replaces the table code that was repeated in the model notebook and in two experiment scripts. It
  reproduces the earlier table exactly (same row sets, night groups, OH groups, control ratios), with three
  differences: rows with ra = dec = 0 in any telescope pointing are excluded (32 corpus rows, 4 of the 4,838
  training rows), the corpus must match the decomposition coefficients (checked), and the ROTI columns are the
  corrected ones. Each run writes `<name>.pkl` and `<name>.json` (input files, corpus checksum, row counts, OH
  groups, test-night scores, package versions); the same record is on the model as `meta`, the OH groups as
  `oh_groups`. Models rebuilt in `skysub/oi6300_models/` (pickles git-ignored, JSON tracked), nested
  cross-validation by nights on 4,834 rows, ensemble of 5: OH, O2, 5577, 7774, 8446 (current) 0.0062 dex, 10.5% of
  rows with a dropped line; plus 5199 0.0056, 13.0%; no Science lines 0.0083. `OI6300Model`: `fit` rejects training
  rows without a valid target, boosting early stopping is switched off explicitly (it was already off below 10,000
  rows). `iono_corpus` CLI takes `--decomp-root` and `--stem`. Description of the current model:
  `skysub/mlp_predictor/OI6300_MODEL.md`. Tests: `sky_decomp/tests/test_oi6300.py` (7 pass). The earlier pickles in
  the experiment `outputs/` directories are kept as history. Not yet read by SkyML.

- `mlp_predictor.roti`: the broadcast navigation file is now the first one with at least 24 GPS satellites
  (`_get_nav`, `MIN_NAV_GPS`), not the first that exists. `BRDC00WRD_S` holds only 8-11 GPS satellites on 28 days
  (MJD 60181-60213), so ROTI on those days came from a third of the rays. The cache for those days was refetched
  (32 satellites; old files kept in `ionosphere_cache/roti/backup_incomplete_nav/`), the bundled ROTI table
  `sky_decomp/data/ionosphere/roti/roti_ctx_...npz` was rebuilt, and the `<arm>_roti_*` and `<arm>_dvtec_event*`
  columns of the ionosphere corpus were replaced on the 31 affected nights (546 rows; rows with a ROTI value
  66% -> 98%, median ray samples 4 -> 13; night 60284 also gained samples from station-days cached after the first
  build). No other column changed. The corpus column `log10_nmf2` is in log10 m^-3: the label was wrong (cm^-3) in
  `iono_corpus.COLUMNS`, the corpus README and the file's `columns_json`; values are unchanged. Models trained
  before this fix used the old ROTI values on those rows: the five `OI6300Model` pickles in
  `experiments_ionospheric_oi_model/outputs/` and the ionospheric-context MLP candidates were not retrained; the two
  Science-line ensembles in `experiments_external_data_v1/science_lines/outputs/` were. Test:
  `sky_decomp/tests/test_roti.py::test_navigation_download_skips_an_incomplete_file`.

- `mlp_predictor.oi6300`: optional Science-spectrum airglow lines as inputs of `OI6300Model` (`sci_lines`, default
  none, so existing models and saved pickles behave as before). Allowed by the user on 2026-11-27: the mesospheric
  control lines `'oh'` and `'o2'`, and `'5577'`, `'7774'`, `'8446'`; `'5199'` is an option to leave out where [N I]
  may be nebular. All enter as Science/SkyNear zenith log ratios (`control_ratio`, `science_lines`); [O I] 6300 itself
  is never an input. Lines a nebula can emit are guarded: the ratio of each is predicted from the sky telescopes and
  the control lines, `line_levels` returns the excess in units of its scatter on nights left out of the fit, and
  `predict` drops a line above `guard` (3) sigma for that exposure and uses the model trained without it (one model
  per subset of the guarded lines; `guard=None` trains the full model only). Test-night sigma on the 4,838 model C
  rows (`experiments_external_data_v1/science_lines/verify_model.py`): no Science lines 0.0084 dex; OH, O2 0.0074;
  plus 5577, 7774, 8446 0.0063 (0.0062 unguarded); plus 5199 0.0057. The guard drops a line on 11-13% of clean rows.
  With 1 dex of emission injected into one Science line the unguarded model is biased by up to 0.010 dex and the
  guarded one is not (`science_lines/REPORT.md`). Ensembles of 5 saved by
  `experiments_external_data_v1/science_lines/train_models.py` in `science_lines/outputs/` (`..._scilines_ens5.pkl`,
  `..._scilines_ni_ens5.pkl` with 5199); the earlier models are unchanged. Not yet read by SkyML. Tests:
  `sky_decomp/tests/test_oi6300.py` (5 pass).

- `mlp_predictor.oi6300` (new): `OI6300Model` predicts the Science [O I] 6300 (slant, R; or the `ATOM_Or`
  coefficient) from the two sky telescopes, log I_sci = log V_sci + a log z_near + (1 - a) log z_far + delta(x), with
  delta a gradient-boosting correction on the sky lines, ctx and ionosphere of all three telescopes and their
  geometry; no Science-spectrum input. `fit(..., members=5)` builds an ensemble of 5 models over random night groups
  (predictions averaged). Inputs are kept only if the Clouds training rows cover the non-Clouds Science
  range (>= 0.9); `predict` returns a quality flag. `clean_rows` (>= 10 fibres, log10 EW > 1.2, valid lines) and
  `equivalent_width` define the training cuts. Trained and validated in
  `experiments_ionospheric_oi_model/notebook_feature_histograms.ipynb` ("Final model") with cross-validation by
  nights for three training sets: LMC+SMC Science, gas-poor Science elsewhere, and both. Trained on both, test-night
  sigma is 0.0075 dex on LMC+SMC and 0.0086 dex on gas-poor Science elsewhere (SkyNear rescaled alone: 0.0129,
  0.0122). Optional extra `oi6300` (scikit-learn). Not yet read by SkyML. Test: `sky_decomp/tests/test_oi6300.py`.

- Ionosphere corpus (`mlp_predictor.iono_corpus`, new): one table with every ionospheric and thermospheric quantity per
  exposure and telescope for the knox 1.3.2 corpus, `sky_decomp/data/ionosphere/corpus/iono_corpus_...npz` (18,640
  rows, 146 columns, 8.7 MB): map and IGRF, IRI/NRLMSIS/HWM14 and model lines, bubble prior, ROTI, per-event dVTEC,
  observed F-region and 5577 coefficients, sky-arm altimeter and q, solar activity, exposure ids, training flag.
  `README.md` there lists each column (unit, source, spread); `diagnostics_cells/iono_corpus_hist.py` draws the
  histograms in `figs/`. Not read by SkyML.

- `mlp_predictor.roti.dvtec_event`: per-event electron deficit on the single ray nearest each pierce point
  (field-aligned, elevation >= 30 deg, +-5 min); `diagnostics_cells/dvtec_events.py` tests it against the F-region
  lines. Inside bubbles the sign and the line ordering are right (7774 slope +0.53 [+0.23, +0.88], 5577 control ~0)
  but the slope is ~1/4 of the physical value because the nearest ray is a median 116 km away, about a bubble's
  width; a correction of the Science prediction does not reduce held-out error. Not used by SkyML.

- ROTI as a context option: `mlp_predictor.roti.roti_at`, `build_table` (`python -m mlp_predictor.roti table`) and
  `bundled_table`; bundled per-exposure table `sky_decomp/data/ionosphere/roti/roti_ctx_...npz` (0.5 MB, 18,640 knox
  rows, row-aligned with the ionosphere table; field-aligned 200 km / 10 min search, rays at 92% of rows).
  `data._augment_triplet_with_roti` appends `iono_log10_roti_max`, `iono_log10_roti_med`, `iono_roti_avail`; inference
  builds them for ensembles that read them, and `IONCTX` becomes `map+thermosphere+roti`. `features_at` uses a sorted
  time window (same result, ~100x faster). Held-out test: no gain over the thermosphere variant (6300 +1.7%
  [-5.2, +9.7]), so no ensemble uses it; the default is unchanged.

- `mlp_predictor.thermosphere` (new): per-telescope F-layer and thermosphere context at the 285 km pierce point.
  IRI-2020 profile (PyIRI) scaled to the UQRG VTEC (hmF2, NmF2, bottom thickness, VTEC/IRI ratio); NRLMSIS 2.1
  (pymsis) O2, N2, O and T at hmF2; HWM14 magnetic-meridional wind and the vertical drift it drives; a Link & Cogger
  (1988) model 6300 brightness, its emission height and a 7774 proxy. New `thermosphere` extra (pymsis, PyIRI);
  HWM14 is compiled by `python -m mlp_predictor.thermosphere build-hwm` from a pinned, SHA256-checked upstream
  commit (needs gfortran). Bundled table `sky_decomp/data/ionosphere/thermosphere/thermo_ctx_...npz` (18,640 knox
  rows, row-aligned with the ionosphere table). `data._augment_triplet_with_thermosphere` appends six `iono_*`
  columns (hmF2, log O2, T, log model 6300, h6300, wind drift); inference builds them for ensembles that use them.
  Notebook variant `IONO_CTX=thermo` (`run_notebook.py --ionoctx-thermo`). Held-out clean MAD vs the ionospheric
  context variant: 6300 -6.3% [-12.9, -0.4], 7774 -3.5%, 8446 -3.4% (-32/-28/-33% vs deployed);
  `diagnostics_cells/thermosphere_signal.py` makes the report figures. `mlp_predictor.roti` now also keeps a
  60-min high-passed vertical TEC perturbation (dvtec) per sample (cache files `*_v2.npz`).

- SkyML runs ensembles that read the ionospheric context: `predict_ifu` builds the nine map and six thermosphere
  `iono_*` columns per telescope (bundled tables first, otherwise IONEX, PyIRI, NRLMSIS and HWM14) and stops with an
  explanatory error when they cannot be built, instead of substituting values. New primary keys `IONCTX`
  (none / map / map+thermosphere) and `IONXSRC`; the per-telescope values, `thermosphere_source` and model versions
  are in `SKYML_META.prediction_diagnostics.triplet`. Exposure 14771 with the thermosphere ensemble: F-line
  coefficients move by <= 0.007 dex; the computed path matches the bundled values to 9e-6. The isolated-branches
  ensemble reproduces 14771 bit for bit. The default ensemble is unchanged.

- Full ionospheric context variant: `data.THERMOSPHERE_EXTRA_NAMES` (NmF2, bottom thickness, VTEC/IRI, N2, O, model
  7774, meridional wind), `BUBBLE_PRIOR_NAMES` (`iono_bubble_p`, Swarm IBP reach probability) and `SKY_LINE_NAMES`
  (`iono_sky_altimeter`, `iono_sky_q`, from the SkyNear/SkyFar amplitudes only; Science carries SkyNear's) with
  their augments, built at inference for ensembles that read them. Notebook `IONO_CTX=full`
  (`run_notebook.py --ionoctx-full`): vs `thermo` 7774 -5.5% [-12.9, +1.8], 8446 -8.8% [-15.7, -1.1], 6300 +2.4%
  (in noise); vs deployed -30 / -32 / -38% (6300 / 7774 / 8446). Review fixes: a 404 for a RINEX day younger than
  4 days is no longer cached as missing; IONEX downloads use per-process temp files; non-finite map RMS raises;
  in-map IONEX EXPONENT records are honoured; incomplete downloads fall through to the next map source; HWM14
  downloads are written atomically. The thermosphere table is now tracked (`.gitignore`) and packaged.

- `mlp_predictor.ionosphere` (new, not yet wired into the context or SkyML): IONEX vertical TEC
  (UPC UQRG 15 min, CODE fallback, daily files cached in `skysub/ionosphere_cache/`) at the 285 km
  pierce point of each telescope (Science, SkyE, SkyW). Also RMS, a +-30 min VTEC trend, IGRF
  dip latitude and declination from the bundled `sky_decomp/data/geomag/igrf_285km_lco.npz`, and
  pierce-point offsets along and across the magnetic meridian. All TEC values are vertical: the
  van Rhijn factor stays applied only once, in `data.airglow_geometry_scale`.
  `python -m mlp_predictor.ionosphere --oi-table ... --out ...` builds the per-exposure table.
  `pyproject.toml` gains `ionosphere` and `geomag` (ppigrf, dev-only) extras.
  Later additions: d log10 VTEC/dt, local VTEC gradient at the pierce point, and sun altitude at the IGRF-traced
  magnetic conjugate point (+8.1 N, -74.5 W).

- `mlp_predictor`: `predict_sky_from_minimal_inputs` now feeds the context columns in the order of the
  ensemble's `ctx_names`, so new columns no longer shift an older model's inputs. The deployed ensemble's order is
  unchanged. `data._augment_triplet_with_ionosphere` adds nine `iono_*` columns per arm, built automatically at
  inference for ensembles trained with them. The new optional model and trainer key `iono_ctx_groups` routes them
  to the listed isolated branches only; it is off by default, and older checkpoints load unchanged.
  `pyproject.toml` gains a dev-only `notebook` extra.
  The bundled `sky_decomp/data/ionosphere/iono_ctx_lvmsframe_median_stack_1.3.2_knox_gaia1over100.npz` (2.9 MB) holds
  the features of 18,640 knox META rows; the augment reads it first, so training on that corpus needs no IONEX
  download. The isolated-branches notebook gains an `IONO_CTX` variant (`run_notebook.py --ionoctx-branches` or
  `--ionoctx-all`) and an `ionoctx-compare` cell. Its corpus root and the 14771 CFrame now follow
  `LVMSKY_DECOMP_DATA_ROOT` and `SAS_BASE_DIR`.

- `mlp_predictor.bubbles` (new, not wired into the context or SkyML): plasma-bubble reach probability per
  telescope. The ESA Swarm IBP climatology (`ibpmodel`, new `bubbles` extra) is calibrated in field-line apex height
  on 2,538 Swarm A/B in-situ bubble-index passes over the LCO sector on the 771 corpus nights (VirES HAPI, cached in
  `skysub/ionosphere_cache/swarm_ibi/`). Calibration: `sky_decomp/data/ionosphere/bubble_reach_calibration.json`.
  `diagnostics_cells/bubble_signal.py` is the go/no-go: no gain on the deployed residual for any line (all 95%
  night-bootstrap intervals contain zero), and Swarm-confirmed bubble exposures do not differ in the internal
  near/far proxy q. Kept as infrastructure for a local measurement (GNSS ROTI); not adopted as a feature.

- `mlp_predictor.roti` (new, not wired into SkyML): GNSS ROTI (5 min scatter of the 30 s geometry-free phase TEC
  rate, GPS L1C/L2W, elevation >= 30 deg) at 285 km pierce points from public BKG 30 s RINEX 3 and broadcast
  navigation (new `roti` extra, `hatanaka==2.8.1`); station-day results cached in `skysub/ionosphere_cache/roti/`,
  raw RINEX not kept. `diagnostics_cells/roti_signal.py` pilot on 201 nights (OAFA, SANT, CORD; 3,568 clean
  exposures): the near/far proxy q doubles when ROTI >= 1 TECU/min at a sky telescope (x2.0, 95% [1.2, 2.9],
  37 nights), but such exposures are 3.8% of the total and adding ROTI gives no cross-validated gain on the
  deployed residual. Candidate use: per-exposure bubble flag, not a model input.

- SkyML plasma-bubble QA: `pipeline.plasma_bubble_qa` computes GNSS ROTI near each telescope's 285 km pierce point
  (`mlp_predictor.roti.exposure_flag`, five IGS stations, RINEX fetched from BKG and cached) and records `BUBBLE`
  (1/0/-1 unknown), `ROTISCI`/`ROTISKE`/`ROTISKW`, the new warning bit `plasma_bubble` (`1 << 26`, appended to
  `sky_decomp.reliability`) and `SKYML_META.plasma_bubble`. Thresholds live in `Settings` (1 TECU/min, 200 km,
  10 min). QA only: never raises and never changes the sky; `--no-bubble-qa` / `bubble_qa=False` skips it.
  Exposure 14771 reproduces `ML_COEF`, `SKY`, `FLUX` and `MED_COEF` bit for bit with `BUBBLE = 0`.

- `mlp_predictor`: optional split of the `ionospheric` group into one group per
  emission mechanism (`data.IONOSPHERIC_SPLIT`, `data.split_ionospheric_group()`),
  a per-group `head_dim` mapping in the model, and a `group_weight_overrides`
  trainer key. Off by default; the deployed ensemble loads and predicts as before.
  Used by `experiments_ionospheric_split_heads_v1` (not adopted).

- `mlp_predictor`: optional isolated airglow branches (`isolated_branches`,
  `isolated_branch_inputs` model/trainer keys): small per-group MLPs that bypass the
  trunk, read the full sci/near/far context plus chosen groups' near/far scores, and
  add to the group's alpha blend. Also `data.split_atomic_group()` moving [O I] 5577
  into its own `oi_green` group (95 km). Off by default; the deployed ensemble loads
  and predicts as before. Used by `experiments_ionospheric_branches_v1`.

- `mlp_predictor`: optional `fixed_blend_alpha` model/trainer key holding a group's
  near/far blend weight fixed instead of learned. Off by default.

- Extend the least-contaminated-fiber median fallback to SkyE/SkyW, targeting
  10 eligible fibers per Sky telescope (Science keeps 50). Persist fallback headers, selection counts
  and a prediction reliability warning. Retain finite `InsufficientProgress`
  median coefficients with their original status and a propagated fit-failure
  bit; invalid inputs and nonfinite coefficients remain fatal.
- Queue block-CLI path lists without scanning CFrame headers or contents first.
  Workers resolve each input and output path independently, with batch progress
  active during preparation. Missing/invalid inputs follow per-worker policies.
- Remove CFrame content hashing from ordinary block calculations and use
  size/mtime metadata for CLI reuse fingerprints. Legacy preparation reuse keeps
  its hash check when no metadata identity exists. Old CLI fingerprints require
  explicit recomputation; metadata identity does not detect same-size/mtime edits.
- Set a three-second default socket timeout when importing `sky_decomp`, covering
  decomposition and Sky Subtraction workers and existing-product validation
  before DRP/Astroquery imports.
- Batch decomposition and Sky Subtraction share CSV LSF loading, physical-fiber
  selection averaging, and fixed-Blue validation. Blue is held fixed; R/Z start
  from the same selected-fiber CSV means and are refined on the target spectrum.
- Reference mode is the batch default and uses the bundled `sky_decomp/data/lsf`
  calibration. CSV median inputs require `FIBER_ROLE`; explicit solar fitting
  and explicitly selected legacy FITS calibration directories remain supported.
- Reference provenance records the CSV manifest SHA256, averaging convention,
  membership use, and per-channel contributor counts in LSF metadata. Previous
  compact caches are invalidated by source and reference fingerprints.

### Validation

- 128 block-CLI, scheduling, block-LSF and compact-product tests passed in the
  Python 3.11 uv runtime, including deferred subprocess workers with successful,
  missing and malformed FITS inputs. Scientific fitting was stubbed in the new
  scheduling integration test; no full Utah exposure was recomputed.
- 35 targeted tests passed in the Python 3.11 uv runtime: shared reference and
  worker/API/compact contracts (27), plus numerical fixed-Blue/R/Z refinement,
  profile-mean, strong-continuum and SkyML compact checks (8).
- No new full-corpus calculation or neural-network training was performed.
