# Conditional CMC calibration

Use one archive per model from the [CMC catalog](https://cmc.ciera.northwestern.edu/index.php).
Verify the archive source before scientific use. Preselect models for metallicity
and tidal environment. The matching step does not check either or reconstruct
the orbit of an observed cluster. Use a fresh output directory for each run.

## Inspect a model

```sh
python src/cmc_calibration.py model.tar.gz --age-myr 12000 --window-myr 2000 --range-msun 0.29 0.81 --out outputs/cmc_inspect
```

The closest snapshot within 50 Myr defines the endpoint. Inspect the actual
age in models.json. The preceding interval is fixed across the entire MLR
and lookback grid. It is a calibration choice independent of the fitted T.

* Fit dN/dm proportional to m^alpha by unbinned maximum likelihood with
  the same two mass limits for both samples. Use current main-sequence
  stellar masses (types 0 and 1), counting binary components separately.
  Require at least 50 stars per sample by default. Delta is the slope of
  ejected stars minus that of the cluster snapshot. The escape log includes
  high-speed ejecta that may never populate a cold tail.
* Interpolate the dynamical history at 101 equally spaced times. Fit
  ln(r_h/r_h,end) = eta ln(M/M_end) through the origin. Inspect log_radius_rms
  and log_mass_span before adoption. A narrow span or curved history can make
  this approximation unreliable. These interpolated times are correlated.
* The spray uses the target's present three-dimensional half-mass radius
  and prescribed mass history. Both the half-mass radius and Plummer scale
  evolve by (M/M_now)^eta during post-release integration. The Chen release
  prescription is unchanged. Omitting mass_evolution.radius_eta retains
  the fixed radius. Inspect mass_history.csv after simulation.

## Prepare a target

```sh
python src/cmc_calibration.py model.tar.gz --age-myr 12000 --window-myr 2000 --config adopted_dynamics.json --html parameter.html --isochrone isochrone.csv --reference response_0.json --scales 0.3 0.3 0.2 --max-distance 2 --out outputs/cmc_target
```

Replace the example paths with the target's coupled configuration, mass
function table, isochrone and reference response. The table supplies the
measured mass interval. Multiple archives can precede the options.
Declare tolerances before fitting. The example scales divide the differences
in natural log mass, natural log half-mass radius and cluster slope respectively.
The maximum distance limits the Euclidean norm of these scaled differences.
These example values carry no statistical confidence interpretation.

Check rejected.json and matches.json. If no model qualifies, retain the
original scenarios. For each accepted pair run a separate conditional study
using its pair_N/adopted_dynamics.json and the response configurations listed
in the same directory's population_prior.json. Keep the two coefficients
together. Similarity weights are descriptive only. No automatic averaging
or changes to the MLR and T grid are applied. Each changed radius history
requires a fresh dynamics run. Report the source hash, window, mass limits,
sample sizes and radius fit diagnostics alongside each result.

## Batch calibration and adaptive checks

Use `python run_priority_model.py --job prepared/job.json --out results_cmc --workers 8 --cmc-settings calibration.json --validate-only` to prepare paired inputs. Remove `--validate-only` to run them. The same settings option is available for priority_queue.py. Only use new jobs with the current modules and a fresh output directory. Without CMC settings the priority workflow retains the three uncalibrated offsets. An existing portable package needs its original software or a new export.

Example calibration.json (illustrative target values and scales only, replace before use):

```json
{
  "manifest": "archives.json",
  "targets": {"example": {"Z": 0.002, "rg_kpc": 8}},
  "window_myr": 2000,
  "environment_log_tolerances": [0.35, 0.5],
  "scales": [0.3, 0.3, 0.2],
  "max_distance": 2
}
```

Use the exact job cluster ID as the target key. The archive manifest is relative to the settings file. Archive paths are relative to the manifest. Supply Z as a mass fraction and rg_kpc as a documented proxy for tidal environment. Both filters use absolute natural log ratios. The loader requires an independently verified source declaration and matching digest. A checksum of an unauthenticated download alone cannot establish its source.

```json
{"archives":[{"path":"model.tar.gz","Z":0.002,"rg_kpc":8,"sha256":"REPLACE","source_verified":false}]}
```

The verified workflow caches archive summaries by digest, parser, age, window and mass limits. It stops on unsupported targets. Inspect catalog.json, matches.json and each pair independently. The low-level cmc_calibration.py inspection command does not authenticate downloads.

New comparison runs use five equally weighted background shapes (original and ±20% linear trends along either map axis, normalized to the original total), two optional particle doublings and 20 recovery trials per truth case. Read comparison/likelihood_grid.csv for the integrated scores. The grid/scores files are intermediate diagnostics with the original background. Review particle_checks.json, adaptive_status.json and model/comparison/recovery/summary.json before interpretation. Recovery reruns the likelihood on fixed sampled nodes and can be expensive. It does not validate the selection of nodes, the physical calibration or confidence coverage.
