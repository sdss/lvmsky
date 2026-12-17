# Block LSF: Sky-fiber categories under the proposed Gaia criteria (v1)

Statistics only. No decomposition or LSF fit was changed or run. The study measures how the Sky fibers
(SkyE + SkyW) of each spectrograph would split under the proposed criteria. It then evaluates the
block-LSF coverage gate for three fiber sets.

## Definitions

- **Gaia flux** `F_*`: `gaia_g_flux`, the summed Gaia DR3 G flux density of all sources inside the fiber
  aperture (17.65 arcsec radius), in erg s^-1 cm^-2 A^-1 at the G pivot.
- **Observed G** `F_obs`: `lvm_flux_plus_sky_g`, the mean of the CFrame flux (source + sky) weighted by
  G transmission x wavelength x trapezoid width. It uses all `MASK == 0` pixels of the native grid.
  **Ratio** = `F_* / F_obs`.
- **Expected noise** `sigma_G`: `lvm_flux_plus_sky_g_err`, the error of that weighted mean from CFrame
  `IVAR` (`decomp_adapter.synthetic_g`). This is the same column the block pipeline writes to its GAIA
  extension. It is also the `lvm_medians` `--gaia-sigma` criterion (`stack.gaia_clean_mask`), except that
  the medians use the SFrame error `lvm_flux_g_err`.
- Categories, for eligible fibers only (eligibility as in `io.select_fibers`: `fibstatus == 0`, complete
  Gaia match, valid fraction >= 0.95):
  - `excluded`: ratio > 1/5.
  - `contaminated`: ratio <= 1/5, at least one Gaia source, and `F_* >= 3 sigma_G`.
  - `clean`: no Gaia source, or `F_* < 3 sigma_G`.
  - `unusable`: not eligible.
- Fiber sets gated:
  - (a) the current selection: `io.select_fibers`, ratio <= 1/100, with its lowest-ratio fill below 10 fibers.
  - (b) `clean`.
  - (c) `clean + contaminated`.
- Gate: the pre-solve checks of `sky_subtraction_block.lsf.fit_supported_block`, with 4 cubic slit
  controls:
  - at least 8 distinct fiberids;
  - slit basis rank 4 and condition number <= 1e3;
  - the selected fibers reach both ends of the spectrograph fiberid domain;
  - maximum gap <= 2 x the largest physical Sky-fiber spacing (35-37).

  Not checked here: per-channel pixel validity, and the failed-arm rule (misfit or Moon glare).

In these exposures `3 sigma_G` corresponds to G = 19.1-19.4 mag (ratio ~0.003). It is therefore stricter
than the current ratio cut of 1/100 (G ~ 18.0). The ratio 1/5 corresponds to G ~ 14.8. Per pixel, a
`contaminated` star is only 0.08-0.14 of the CFrame pixel noise (median, 4000-9000 A).

## Results

`outputs/block_stats_*.csv` holds one row per exposure and spectrograph: counts per category and
telescope, and the gate for (a), (b) and (c). `outputs/sky_fibers_*.csv` holds one row per Sky fiber.
`outputs/inputs_*.json` records the inputs.

| Exposure (source) | SP | SkyE excl/cont/clean | SkyW excl/cont/clean | (a) current | (b) clean | (c) clean+cont |
|---|---|---|---|---|---|---|
| 43992 (CFrame) | 1 | 0/1/18 | 1/15/4 | 27, gap 71: **fallback** | 22: **fallback** (edge) | 38, gap 36: fit |
| 43992 | 2 | 0/1/18 | 0/10/10 | 31: **fallback** (edge) | 28: **fallback** (edge) | 39, gap 35: fit |
| 43992 | 3 | 0/3/16 | 1/13/6 | 29: **fallback** (edge) | 22: **fallback** (edge) | 38, gap 35: fit |
| 14414 (1.3.2 CFrame) | 1 | 0/2/17 | 0/2/17 | 36: fit | 34: fit | 38: fit |
| 14414 | 2 | 0/3/16 | 0/5/14 | 37: fit | 30: fit | 38: fit |
| 14414 | 3 | 0/4/15 | 0/2/18 | 38: fit | 33: fit | 39: fit |
| 7855 (SkyML GAIA ext.) | 1 | 0/5/14 | 0/1/19 | 37: fit | 33: fit | 39: fit |
| 7855 | 2 | 1/5/13 | 0/2/18 | 37: fit | 31, gap 72: **fallback** | 38: fit |
| 7855 | 3 | 0/8/11 | 0/2/18 | 37: fit | 29: fit | 39: fit |

Each spectrograph has 39-40 Sky fibers. One SkyE fiber per spectrograph is `unusable`
(`fibstatus != 0`). The current selection (a) reproduces the production outcome: 43992 falls back in all
six blocks, and 7855 and 14414 fit all six. The SkyML GAIA extension of 43992 gives the same gate
results as its CFrame. In SP3 it has 1 SkyE fiber `contaminated` instead of 3 (sky rows with own-airmass
scaling).

### Caveats

- The 43992 CFrame under `redux/1.4.0-alpha/` has `DRPVER = 1.3.2` in its header. The 1.4.0-alpha
  14414 CFrame was still downloading, so the 1.3.2 CFrame was used.

## Gaia source: DR3 at MAST, DR4 at ARI (2026-12-17)

ARI TAP now exposes only `gaiadr4.*`, so the production query against `gaiadr3.gaia_source` fails there.
The lvmdrp copy of lvmsky (lvmdrp `126abcc0`, Knox Long, 2026-12-08) does not use DR4. It takes the
lvmsky commit `7743b45` (branch `lvmdrp_140alpha`, not in `oi-dedicated-mlp`), which queries Gaia DR3 at
MAST:
- service `https://mast.stsci.edu/vo-tap/api/v0.1/gaiadr3`, table `dbo.gaia_source`;
- one cone per telescope (per fiber when a group spans more than 0.5 deg), matched to the fibers
  locally;
- the service is chosen with `LVMSKY_GAIA_SERVICE` (default `mast`).

`skyfiber_stats.py --gaia mast-dr3` repeats that method. `--gaia ari-dr4` runs the production upload join
with `gaiadr3` replaced by `gaiadr4`; the DR4 `gaia_source` has the same five columns. Results on
43992 and 14414 (`outputs/*_mastdr3_check.*`, `outputs/*_aridr4_check.*`):

- MAST DR3 against the cached DR3 fiber files: the same number of sources in 99.7-99.9% of fibers, and
  identical Sky-fiber categories.
- DR4 against DR3:
  - 4-10% more sources (8069 vs 7310, 11138 vs 10675). The extra sources are all faint: the number
    with G < 19.3 agrees within 1%.
  - For the same stars, G(DR4) - G(DR3) = +0.019 / +0.024 mag (MAD 0.004-0.006), i.e. about 2% less flux.
  - DR3 has 4 / 71 sources without G, which make their fibers ineligible; DR4 has none.
  - Sky-fiber categories change by 0-2 fibers per exposure (43992 SkyW: 31 -> 30 clean under 1/100).

The five 1.3.2 CFrames without a cache (19014, 42157, 47284, 19943, 62078) were added with MAST DR3
(`outputs/*_mastdr3_more.*`).

## Clean criteria compared (`thresholds.py`, `outputs/thresholds.csv`)

Eight exposures (43992, 14414, 7855, 19014, 42157, 47284, 19943, 62078) give 24 spectrographs. Exclusion
is ratio > 1/2 throughout: 3 fibers in all.

What each cut means in G magnitude (median over the Sky fibers that hold a star):

| Exposure | 3 sigma_G as a ratio | 3 sigma_G | 1/100 | 1/50 | 1/30 | 1/10 | 1/2 |
|---|---|---|---|---|---|---|---|
| 14414 | 1/327 | 19.3 | 18.0 | 17.2 | 16.7 | 15.5 | 13.8 |
| 19014 | 1/315 | 19.3 | 18.1 | 17.3 | 16.8 | 15.6 | 13.8 |
| 19943 | 1/758 | 18.8 | 16.6 | 15.8 | 15.2 | 14.1 | 12.3 |
| 42157 | 1/1011 | 18.4 | 15.9 | 15.1 | 14.5 | 13.4 | 11.6 |
| 43992 | 1/284 | 19.4 | 18.3 | 17.5 | 17.0 | 15.8 | 14.1 |
| 47284 | 1/851 | 18.5 | 16.1 | 15.4 | 14.8 | 13.6 | 11.9 |
| 62078 | 1/198 | 19.3 | 18.5 | 17.8 | 17.2 | 16.0 | 14.3 |
| 7855 | 1/439 | 19.3 | 17.7 | 17.0 | 16.4 | 15.2 | 13.5 |

The 3 sigma_G cut stays at G = 18.4-19.4, because it is a noise limit. A ratio cut moves by about 2.5 mag
with sky brightness: on bright skies (42157, 47284) 1/100 already admits G ~ 16 stars.

Counts and gate over the 24 spectrographs. Edge 1 is the current rule: a selected fiber at the first and
last fiberid of the spectrograph. Edges 2 and 3 accept a selected fiber among the 2 or 3 outermost Sky
fibers at each end.

| Clean if | clean / SP, median [range] | contaminated / SP | clean only: edge 1 / 2 / 3 | clean + contaminated: edge 1 / 2 / 3 |
|---|---|---|---|---|
| < 3 sigma_G | 32 [22-39] | 6 [0-17] | 12 / 15 / 15 of 24 | 24 / 24 / 24 |
| ratio <= 1/100 | 36 [27-39] | 2 [0-12] | 18 / 22 / 22 | 24 / 24 / 24 |
| ratio <= 1/50 | 37 [28-39] | 1 [0-11] | 20 / 23 / 23 | 24 / 24 / 24 |
| ratio <= 1/30 | 38 [31-39] | 1 [0-8] | 20 / 23 / 23 | 24 / 24 / 24 |
| ratio <= 1/10 | 38 [35-39] | 0 [0-4] | 23 / 24 / 24 | 24 / 24 / 24 |

Under 3 sigma_G the clean-only failures that remain at edge 2 are large gaps (gap > 70). Under 1/100-1/30
the remaining failure is 43992 SP1 (gap) and, under 1/100, 62078 SP3 (gap). Per exposure and
spectrograph see `outputs/thresholds.csv`.

## Block against median FWHM in existing products (`fwhm_ratio.py`, `outputs/fwhm_ratio.csv`)

For every fiber row the ratio is FWHM_block / FWHM_median. FWHM_block comes from the product `LSF`
extension. FWHM_median is the median-decomposition LSF of the same telescope type (`MED_LSF_*`: Science
for Science rows, own telescope for Sky rows). R is taken at 5800-7500 A, Z at 7600-9700 A.

| Exposure | Block | Channel | Median ratio over fibers [p5, p95] | Largest pointwise abs(ratio - 1) |
|---|---|---|---|---|
| 7855 | fitted | R | Sci 1.017 [1.011, 1.025]; SkyE 1.015; SkyW 1.012 | 0.079 |
| 7855 | fitted | Z | Sci 1.002 [0.978, 1.016]; SkyE 1.013; SkyW 1.012 | 0.071 |
| 43992 | fallback | R/Z | Sci 1.000; Sky 0.994-1.007 (Science median against own median) | 0.014 |

A fitted block stays within 8% of the median at every pixel, so a 30% fallback threshold leaves a wide
margin.

## Run time (Utah, block products of 7855 and 43992)

`SKYML_META.elapsed_seconds` is 68 s per exposure with 8 jobs, preparation included. Of that, the block
LSF takes 5.5 s:
- 5.0 s building the per-fiber design tensors;
- 0.3 s normal equations;
- 0.16 s solves (0.03 s per block);
- 0.02 s Sky-fiber coefficients, which are the median coefficients.

43992, falling back, spends 4.1 s on the block LSF.

## Reproduce

```bash
python -m skysub.experiments_block_lsf_skyfibers_v1.skyfiber_stats --tag local \
  --cframe 43992_cf=.../lvmCFrame-00043992.fits 14414_cf132=.../lvmCFrame-00014414.fits \
  --skyml 7855_skyml=.../lvmSFrame-skyml-block-oi-00007855.fits 43992_skyml=.../lvmSFrame-skyml-block-oi-00043992.fits
python -m skysub.experiments_block_lsf_skyfibers_v1.skyfiber_stats --gaia mast-dr3 --tag mastdr3_more --cframe 19014_cf132=... ...
python -m skysub.experiments_block_lsf_skyfibers_v1.thresholds local mastdr3_more
python -m skysub.experiments_block_lsf_skyfibers_v1.fwhm_ratio .../lvmSFrame-skyml-block-oi-00007855.fits .../lvmSFrame-skyml-block-oi-00043992.fits
```

The first rows of this README (categories with exclusion at 1/5, the (a)/(b)/(c) table) are the first
pass. The threshold comparison above supersedes their exclusion level.
