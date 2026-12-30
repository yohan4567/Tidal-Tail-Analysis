# Tidal Tail Analysis

Simulate the tidal tails of globular clusters, model which stars Gaia can detect, and compare the predicted star counts with observations to estimate a conditional mass-loss rate.

[Setup and data](docs/SETUP_AND_DATA.md) · [Analysis guide](docs/ANALYSIS_GUIDE.md) · [研究方法](docs/EXPERIMENTAL_METHOD_ZH.md) · [All documentation](docs/README.md)

## Try it with synthetic data

Run these commands in PowerShell with Python 3.11. The example fits a synthetic star-count template and requires no Gaia download.

```powershell
git clone https://github.com/yohan4567/Tidal-Tail-Analysis.git
cd Tidal-Tail-Analysis
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe src/fit_rate.py --demo --out outputs/demo.json
```

On Linux or macOS, use `.venv/bin/python`. The demo saves a new JSON file. Choose a different output name to repeat it.

## Choose a workflow

| Goal | Where to start |
| --- | --- |
| Run a simulation using the [Pal 5 configuration](configs/Pal5.json) | [Particle spray and model scales](docs/ANALYSIS_GUIDE.md#stream-simulations-and-model-scales) |
| Prepare Gaia observations for a new cluster | [New cluster guide](docs/FRESH_GC_RUN.md) |
| Run a prepared analysis on another PC | [Transfer and verification](docs/operations/NGC362_GIT_CLONE.md) |
| Compare escape rates and lookback times | [Adaptive search](docs/ANALYSIS_GUIDE.md#adaptive-escape-rate-search) |
| Interpret Pal 5 and other cluster-specific scenarios | [Pal 5 reference and sensitivity runs](docs/ANALYSIS_GUIDE.md#pal-5-reporting-convention) · [Paired radius histories](docs/ANALYSIS_GUIDE.md#paired-radius-histories) |
| Calibrate the mass function and radius evolution | [CMC model matching](docs/methods/CMC_CALIBRATION.md) |
| Test how CMC escape slopes transfer across models | [16-cluster diagnostics](docs/methods/CMC_TRANSFER_16.md) |
| Assess the results | [Validation](docs/validation/VALIDATION.md) · [Reporting limits](docs/methods/ABSOLUTE_RATE_REQUIREMENTS_ZH.md) |

**For real observations**, supply the Gaia fields, calibration products and external selection project described in the setup guide. Inferred rates depend on the assumed stellar population, selection function, background and dynamics.

## Repository map

- [src/](src/README.md) contains the analysis code and a guide to the main modules.
- [configs/](configs/) and [examples/](examples/) contain cluster settings and synthetic inputs.
- [scripts/](scripts/) contains PowerShell launchers and the report generator.
- [tools/](tools/README.md) contains validation, plotting, transfer and benchmark utilities.
- [tests/](tests/) contains the [core tests](.github/workflows/tests.yml) and local integration tests.
- [docs/](docs/README.md) contains methods, operations and selected results.

Run commands from the repository root. The five main launchers still accept their previous arguments. For other scripts, use `python src/<script>.py` or the [tool commands](tools/README.md). Existing portable bundles retain their own launchers. Keep the original code version for a checkpoint that requires matching source hashes.

[MIT License](LICENSE) · External software and datasets retain their own terms.
