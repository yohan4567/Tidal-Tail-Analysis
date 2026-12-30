# CMC transfer diagnostics for the 16-cluster sample

Run from the repository root with the [analysis environment](../SETUP_AND_DATA.md).
This study compares predicted and simulated escape slopes. It does not alter
production jobs, adopt a CMC model, or compute new mass-loss rates.

## Check the installation

The commands below require only the repository and its Python dependencies.
The tests use a small synthetic archive and do not download any data.

~~~powershell
python src/cmc_snapshot_cache.py --help
python src/cmc_binary_index.py --help
python src/cmc_transfer_study.py --help
python -m unittest tests.test_cmc_calibration tests.test_cmc_transfer
~~~

## Run with external data

1. Build the reusable cache from the pinned local CMC survey. Each
   `outputs/cmc_survey/exploratory/fit_ID.json` pins one ID and SHA-256.
   `ID.json` names the archive and repeats the ID and digest. Place the named
   archives under `exploratory/`. When `85.json` is absent, model 85 uses
   `../mf_catalogs/pilot_unverified.tar.gz` relative to the survey directory.
   No script within a tar is executed. Use a new cache
   after any change to an archive or parser. Local pins provide integrity only.
2. Set the iso folder to contain CLUSTER.dat and CLUSTER.json from
   [fetch_isochrone.py](../../src/fetch_isochrone.py) (CMD 3.8, Gaia EDR3, Av=0, age from the survey table
   and [M/H] = log10(Z_proxy/0.02) rounded to four decimals). Keep the
   unreddened input. The study adds one constant G extinction per cluster.
   Missing isochrones disable the G diagnostic for the affected rows.
3. Use a fresh result folder. Check status.json, rejected.csv, targets.csv,
   candidates.csv, folds.csv, validation.csv, sensitivity.csv and M4_versions.csv.

~~~powershell
python src/cmc_snapshot_cache.py --cache outputs/cmc16_v1/cache --workers 3
python src/cmc_transfer_study.py --cache outputs/cmc16_v1/cache --iso outputs/cmc16_v1/iso --out outputs/cmc16_v1/repeat
~~~

Inputs outside Git include the survey's parameter.html, CMC_29.csv,
Kremer_A1.csv, CMC archives and the sibling study's master_clusters.csv.
Both commands accept `--survey PATH`. The study uses `catalogs/master_clusters.csv`
under the external study selected by `GC_TIDAL_STUDY` or the default sibling
project. Pass `--master PATH` to specify the CSV directly. The frozen registry and HTML
must agree on source digest, slope, error and measured mass interval.
The second M4 case uses the same simulations with the published
0.14–0.80 interval and slope (Table B1). It is excluded from the primary scores.
The 16 targets exclude NGC 362. CMC archives are generic simulations. Their
availability does not add observed targets.

## Paired mass-function check

Run these commands after building the main snapshot cache. The first command
reads the pinned archives again because the existing cache stores component
masses without binary flags. It writes a separate reusable binary index.

~~~powershell
python src/cmc_binary_index.py --cache outputs/cmc16_v1/cache --out outputs/cmc_mf_v2/binary --workers 4
python src/cmc_transfer_study.py --cache outputs/cmc16_v1/cache --binary-index outputs/cmc_mf_v2/binary --iso outputs/cmc16_v1/iso --out outputs/cmc_mf_v2/paired
~~~

Use a new output folder for each study. Require a successful exit and
`status.json` with `paired_mf_audit=true` and `status=diagnostics_complete`.

* The primary reference is the [frozen catalogue](https://people.smp.uq.edu.au/HolgerBaumgardt/globular/parameter.html).
  The [comparison data](../../configs/cmc_mf_table_b1.csv) transcribe the mass
  limits, single slope and its uncertainty, and the two slope estimates
  from [Baumgardt et al. (2023), Table B1](https://arxiv.org/pdf/2303.01636#page=17).
  Only the mass-function inputs change. The cluster age, model, snapshot and
  escape window stay fixed. Broken-law checks use Table B1 slopes only when
  the single-slope reference and both mass limits and error agree with that table.
* Use current stellar masses in solar masses and main-sequence types 0 and 1.
  Fit a truncated power law dN/dm proportional to m^alpha by unbinned maximum
  likelihood over the same closed interval for the endpoint and escaping stars.
  Count events in (epoch - 2000 Myr, epoch]. Require at least 50 stars per fit.
  Delta is alpha_esc minus alpha_gc. The exposure exponent gamma has its own
  time sampling requirements. Those gates are unchanged.
* Count each MS component separately in the baseline. The singles diagnostic
  excludes both members of a binary at the snapshot or escape event respectively.
  Preserve repeated masses and identical escape records. The two choices test
  dependence on multiplicity. Neither reconstructs unresolved HST photometry.
  [Sections 3 and 4 of the paper](https://arxiv.org/pdf/2303.01636#page=3)
  describe photometric selection, radial fits and model-based global inference.
  The input global slopes remain published estimates. A complete comparison
  would require the corresponding field selection, completeness and photometry.
* `mf_pairs.csv` holds four paired measurements per accepted age epoch. Identical
  reference values produce duplicate controls. The flag `hi_above_iso_ms`
  compares the published upper limit with the target PARSEC main sequence.
  It never truncates the comparison or changes the published slope.
* `mf_summary.csv` uses age and structure only to select one snapshot per
  qualifying model, minimizing the existing distance with earlier age as the
  tie-break. All versions use that snapshot. Empty cells indicate missing
  matches or rejected fits. The median is descriptive, and max_abs_shift is the
  largest absolute paired change in delta. Bracket refers to the range of model
  global slopes around the observed point estimate, without error inflation.
  Shared models and repeated epochs are correlated. No row authorizes an MLR.

## Cache checks

The cache records the archive digest, model ID and the two parser source
digests. The current parser normalizes CRLF to LF for these source digests.
The [compatibility list](../../configs/cmc_cache_compatibility.json) pairs the
current parser with the exact pre-move version used for the 30 local models.
The archive extraction and component selection logic are unchanged. Other
parser versions require a new cache unless independently checked. The study
records both the running parser and the parser for each cache in `status.json`.
These checks do not establish the origin of the downloaded archives.

## Stage 1

- Use VandenBerg et al. (2013) Table 2 fit errors for the 13 matching ages.
  Retain the legacy 50 Myr diagnostic tolerance for Pal 5, NGC 2298 and NGC 6093.
  This is not a measured age uncertainty. Use every eligible epoch at or after
  10 Gyr. Retain the nearest epoch with age_ok=False if none match.
- Inspect mass and radius histories only on their last non-decreasing segment.
  Require coverage of the entire trailing 2 Gyr. Compare the fitted radius
  exponent with log_radius_rms and log_mass_span. It is never automatically adopted.
- Use main-sequence component masses in the target interval. For each mass cell,
  integrate linearly interpolated member counts in time, including partial
  intervals. Fit a mass-dependent escape rate by matching the mean log mass
  of actual escapes to the exposure-weighted mean under a power-law tilt.
  Compare 256 and 128 log cells. At least 50 members and escapes are required.
  The energy sign split tests sensitivity only. Positive energy does not
  identify all high-speed ejecta or isolate a cold tidal tail.
- The time-supported subset requires at least three overlapping intervals and
  no contributing snapshot gap above 1 Gyr. On sparse windows, short_gamma
  uses the available shorter interval with at least two gaps, no gap above
  1 Gyr, and at least 0.5 Gyr total. It never replaces the 2 Gyr fit.
- D is the norm of log mass, log half-mass radius, log environment-radius
  and log Z residuals scaled by 0.3, 0.3, ln(2) and 0.5 ln(10).
  D <= 2 and target/model ratios within a factor of two for filling and
  age/trh are exploratory screens. The proxies assume a flat 220 km/s
  circular orbit, rg=sqrt(pericentre*apocentre) for targets and mean stellar
  mass 0.5 Msun. Neither proxy is a measured orbital history. Alpha is held
  out of D. Check alpha_bracketed for support of the observed central slope
  among time- and structure-matched models, separate from alpha_in_age_range.
- The descriptive target estimate uses up to three nearest distinct archives
  in the strictest available pool. The pool column records any fallback.
  Exploratory estimates do not pass automatically into production.

## Stage 2

Within each target age and mass selection, retain the nearest-age epoch per
model. Leave the entire model out, average three other nearest models' offsets
and compare to fixed offsets. Fewer than four archives gives no validation.
No actual target escape labels are available. These are tests on simulated
clusters under each target's measurement conditions.

- age_window retains sparse windows. time_supported restricts both training
  and testing. nearest_age_stress allows out-of-age epochs for diagnosis only.
- error_alpha is predicted minus empirical escaper slope. K is expected counts
  per solar mass in the same MS interval. Errors are log10(K_pred/K_empirical).
  ms06 counts masses >=0.6 Msun. g20 uses the target PARSEC MS up to its
  turnoff, distance and A_G=0.83627*3.1*E(B-V), G<20. No extrapolation beyond
  the MS. Zero support or zero counts yield no log score. Check fold counts.
  Neither statistic includes remnants, giants, survey completeness or full selection.
- Optional --responses DIRECTORY accepts CLUSTER.csv with mass_msun and
  probability covering the tested intervals including the M4 sensitivity row.
  Supply independent, pre-averaged MS response curves. Predicted and held-out
  counts use the same piecewise linear probability. A curve is not a substitute
  for validating the spatial selection and the full evolutionary population.
- Average squared and signed errors within each held-out archive, then equally
  across archives. Folds across clusters reuse models and are correlated.
  The method with the smallest score does not automatically become a prior.
  sensitivity.csv tests +/-1 sigma in the target slope and continuous broken
  laws with fixed published slopes where available. It does not provide intervals.

Sources: [VandenBerg et al., Table 2](https://arxiv.org/pdf/1308.2257#page=122),
[Baumgardt et al., Table B1](https://arxiv.org/pdf/2303.01636#page=17),
[Kremer et al., Table A1](https://arxiv.org/pdf/1911.00018).
