# Block LSF with Gaia-contaminated Sky fibers (v1)

Follows `experiments_block_lsf_skyfibers_v1`, which holds the statistics. This study implements the
user's algorithm (2026-12-17) as a driver around the production block code. It does not change the
package and writes no SFrame. Its outputs are the block LSF, per-fiber FWHM ratios and figures.

**Ported to the package on 2026-12-17** (`skysub/sky_subtraction_block/`). On 43992 and 14414 `pipeline.run`
reproduces this driver exactly: the block coefficients and the rendered SKY differ by 0.0. Outputs are in
`outputs/package/`.

## Algorithm (`block_contaminated.py`, mode `new`)

1. **Sky fibers.** Fibers of a usable arm with `io.select_fibers` eligibility are split by the Gaia ratio
   (the `GAIA` extension of the preparation: Gaia DR3 G flux / observed G flux):
   - excluded: ratio > 1/5;
   - contaminated: 1/100 < ratio <= 1/5;
   - clean: ratio <= 1/100 or no source.
2. **Clean fibers** keep the telescope-median coefficients (`MED_COEF`), as in production.
3. **Contaminated fibers** use the telescope median decomposition model:
   - Moon, Zodi and diffuse coefficients are held at the median values;
   - all line coefficients are refitted (OH, atomic, O I recombination, O2), nonnegative;
   - a cubic B-spline in wavelength is added, with knots every 500 A over 3600-9800 A (15 basis
     functions); its coefficients are nonnegative, so the star term is nonnegative at every wavelength
     (user decision 2026-12-17);
   - the fit is the production QP (`_fit_design`, CFrame IVAR, `MED_FIT_MASK`), on the native grid.

   The design matrices are shared by all fibers of one telescope type (0.03 s to build).
4. **Block fit.** The spline enters the block fit as a fixed term: the fiber's flux minus the spline.
   The coverage gate requires:
   - at least 8 positions;
   - slit basis rank 4 and condition number <= 1e3;
   - a fiber among the 3 outermost Sky fibers at each end;
   - maximum gap <= 2x the physical Sky-fiber spacing.

   Otherwise, and on solver failure, `fit_supported_block` adopts the Science-median LSF.
5. **Iteration.** The contaminated fibers are refitted with the block LSF at their own slit position, and
   the blocks are refitted. This repeats until the Sky-fiber FWHM changes by less than 1% (at most 4 block
   fits).
6. **FWHM guard.** A fitted block is replaced by the Science-median reference if, at any fiber of its
   spectrograph (Science, SkyE, SkyW) and any R or Z pixel, its FWHM differs from the median LSF of that
   telescope type by more than 50% (user decision 2026-12-17). The per-block median ratio and largest
   deviation per telescope type are written to `*_block_qa.csv` (proposed header metrics).
7. **FWHM ratio.** For every fiber of each telescope type (Science, SkyE, SkyW): FWHM of the block LSF
   at the fiber / FWHM of the median-decomposition LSF of that telescope type. Computed on R and Z native
   pixels with the production FWHM code (`science._fwhm_rows`, `rendering.fwhm_grid`).

Mode `production` repeats the production block fit, with the preparation's `selected_fiberids`, median
coefficients and the strict gate. **Check:** on 7855 it reproduces the stored `BLOCK_LSF_COEF` of the
Utah product to 1.4e-9 (largest coefficient 0.32).

## Inputs

| Exposure | Preparation (seed) | CFrame |
|---|---|---|
| 43992 | Utah block product `ivan/1.4.0-alpha1/test/lvmSFrame-skyml-block-oi-00043992.fits` | `1.4.0-alpha/.../lvmCFrame-00043992.fits` (size and mtime equal to the product's `input_stat`) |
| 7855 | Utah block product `...-00007855.fits` | `1.4.0-alpha/1027XX/1027961/60265/lvmCFrame-00007855.fits` (downloaded 2026-12-17) |
| 14414 | local preparation `outputs/prep/lvmSFrame-skyml-preparation-00014414.fits` (1.4.0-alpha ensemble and [O I] models, context tables, bubble QA off; 25 s) | `1.4.0-alpha/.../lvmCFrame-00014414.fits` |

## Results (nonnegative spline, 50% guard; run 2026-12-17)

| Exposure | Fibers clean / contaminated / excluded | Blocks fitted: production / new | Block fits until converged | Contaminated fits, reduced chi2 |
|---|---|---|---|---|
| 43992 | 87 / 28 / 2 | 0/6 / 6/6 | 2 (change 0.31%) | 1.17-3.25 (median 1.49) |
| 14414 | 110 / 5 / 0 | 6/6 / 6/6 | 2 (0.32%) | 1.56-1.72 |
| 7855 | 111 / 5 / 1 | 6/6 / 6/6 | 2 (0.07%) | 2.03-2.59 |

The 50% guard did not trigger in any block. All contaminated-fiber fits converged.

### FWHM ratio statistics

The quantity is FWHM_block / FWHM_median of the same telescope type, in percent of the FWHM (not
pixels). Rows: Science 1801 fibers, SkyE and SkyW 54+54 rows of each exposure; all native R or Z pixels
(`outputs/statistics_fwhm_ratio.csv`).

| Exposure | Channel | Fiber medians of the ratio (Sci) | Pixel deviation p50 / p99 / max, Sci | Max, SkyE / SkyW | Pixels > 10% |
|---|---|---|---|---|---|
| 43992 | R | 0.990-1.030 | 1.6 / 3.9 / 9.1% | 8.4 / 7.9% | 0 |
| 43992 | Z | 0.988-1.034 | 1.5 / 5.4 / 6.9% | 6.5 / 6.6% | 0 |
| 14414 | R | 1.009-1.040 | 2.3 / 5.9 / 10.2% | 9.9 / 9.8% | 0.002% |
| 14414 | Z | 0.986-1.022 | 1.2 / 8.7 / 20.6% | 18.9 / 23.0% | 0.6-1.2% |
| 7855 | R | 1.000-1.027 | 1.9 / 3.8 / 6.3% | 5.7 / 4.2% | 0 |
| 7855 | Z | 0.976-1.017 | 1.1 / 5.7 / 7.6% | 6.8 / 7.2% | 0 |

- **Controls (14414, 7855).** The new block FWHM equals the production one to a median of 0.07-0.1% and
  at most 1.3% (R) / 0.5% (Z).
- **Failing case (43992).** All six blocks are now fitted; production fell back in all six.
- The largest deviations sit at the slit edges (fibers 1, 647-651, 1297-1305, 1943-1944) and at the
  channel edges.
- **14414 SP3 Z.** The tail above 10% (about 1% of pixels) sits at the SP3 slit edge, 7450-7800 A, and is
  present in production too. It is physical:
  - the per-fiber survey LSF calibration of the same fibers is 5-9% wider than the Science median there;
  - the block agrees with the survey to within 2-6% (fibers 1299-1940, 7460-7700 A);
  - the Science median averages all three spectrographs and so underestimates SP3 at that position.

### Sky-line residuals

Residual r = CFrame flux - rendered sky, per Science fiber, with the baseline (median of r at
|dlambda| > 4 A within +-12 A) removed. The sky is the production render (`evaluate_science`: block R/Z,
survey B, sky-arm residual transfer); it reproduces the stored Utah SKY of 7855 to 8e-8 relative.

Metric: sum |r| / sum sky over the line core (+-3 A), median over the lines of a channel and then over the
Science fibers. Core chi2 uses the CFrame IVAR. Source emission is included, so the R value (which
contains [O I] 6300) has a floor from the target.

| Exposure | Mode | R lines 6300, 6864, 7316: median / p90, core chi2 | Z lines 7914, 8430, 8886, 9376: median / p90, core chi2 |
|---|---|---|---|
| 43992 | production (Science-median fallback) | 5.54 / 7.07%, 2.20 | 2.93 / 4.30%, 4.23 |
| 43992 | new (block) | 5.37 / 6.76%, 2.08 | **2.30 / 2.98%, 2.80** |
| 14414 | production | 5.44 / 7.16%, 1.65 | 2.51 / 3.16%, 2.36 |
| 14414 | new | 5.44 / 7.17%, 1.66 | 2.51 / 3.16%, 2.35 |
| 7855 | production | 5.93 / 7.11%, 3.89 | 2.29 / 3.09%, 7.96 |
| 7855 | new | 5.93 / 7.11%, 3.89 | 2.29 / 3.09%, 7.94 |

- On 43992 the block LSF removes the antisymmetric Z residual of the fallback (7914 A, SP1 and SP3). The Z
  core chi2 falls from 4.2 to 2.8, and the fiber-to-fiber structure along SP1 (fibers 300-650) disappears.
- R changes little: the fallback was already close there.
- On the controls the residuals are unchanged, as expected from the 0.1% FWHM agreement.

### Time (laptop, one process)

| Exposure | Contaminated fits per pass | Block fits per pass | Driver total without render: production / new |
|---|---|---|---|
| 43992 (28 fibers) | 4.1-5.0 s | 0.35 s | 4.5 / 16 s |
| 14414 (5 fibers) | 0.55-0.61 s | 0.25 s | 4.3 / 6.7 s |
| 7855 (5 fibers) | 0.71-0.95 s | 0.37 s | 7.7 / 9.7 s |

- The nonnegative spline makes the fits slower than the free-sign version (0.11-0.19 s per fiber and
  pass, against 0.07-0.11 s).
- Production takes 68 s per exposure with 8 jobs. On that scale the addition is about 2 s for typical
  exposures and about 10 s single-threaded for 43992. The fiber fits are independent.

## Code review notes (2026-12-17)

- The driver's `production` mode reproduces the stored 7855 block coefficients to 1.4e-9, and its render
  reproduces the stored SKY to 8e-8.
- `fallback` writes the same coefficients as `fit_supported_block` (Science-median reference repeated on
  the slit basis).
- `run.json` records `converged`. The flag was added after these runs; all of them converged in 2 block
  fits.
- **Not yet handled: failed arm + edge gate.** With a failed sky arm, the edge gate still counts the
  outermost Sky fibers of both arms, as production does. A port should take the outermost fibers of the
  usable arm.
- The 6300 A residual includes target emission; the metric is not a pure sky diagnostic in R.

## Figures (`outputs/figures/`)

- `statistics_fwhm_ratio.png`: per-fiber median of the ratio (histograms) and the fraction of fiber
  pixels above a given |ratio - 1| (log), R and Z, three exposures, with the 30% and 50% lines.
- `<exp>_line_residual_profiles.png`: mean Science residual around eight sky lines per spectrograph,
  production (top) against new (bottom). Gray dashed lines: +-1 sigma of the mean from the CFrame IVAR.
- `<exp>_line_residual_fibers.png`: core residual fraction per Science fiber, production and new.
- `<exp>_<mode>_fwhm_ratio_fibers.png`: per fiber, the median over pixels of the ratio and the largest
  pixel deviation.
- `<exp>_<mode>_fwhm_ratio_map.png`: ratio - 1 in % over wavelength x fiber row, for Science, SkyE and
  SkyW (2:1:1).
- `<exp>_<mode>_fwhm_ratio_examples.png`: ratio against wavelength for selected fibers.

## Fallback criteria (decided 2026-12-17)

The Science-median reference replaces a block when:
1. its FWHM deviates by more than 50% from the median LSF of the telescope type at any fiber of the
   spectrograph (new);
2. the coverage gate fails (too few fibers, all excluded, missing edge, large gap, singular slit basis);
3. the block solver fails.

Two arm-level rules also apply: an arm with a median misfit or Moon glare is excluded, and both arms
failing is an error.

## Reproduce

```bash
python -m skysub.experiments_block_lsf_contaminated_v1.block_contaminated <seed> <cframe> --label 43992 --mode new --render
python -m skysub.experiments_block_lsf_contaminated_v1.block_contaminated <seed> <cframe> --label 43992 --mode production --render
python -m skysub.experiments_block_lsf_contaminated_v1.plots 43992:new 14414:new 7855:new
python -m skysub.experiments_block_lsf_contaminated_v1.plots residuals 43992 14414 7855
```
