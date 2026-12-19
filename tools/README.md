# Research utilities

Run these modules from the repository root. For example, `python -m tools.benchmarks.benchmark_batch --help`. Use `--help` to check required inputs where supported. The two summary jobs read fixed historical paths in `outputs/` and write reports there.

## Benchmarks

- `python -m tools.benchmarks.benchmark_batch`
- `python -m tools.benchmarks.benchmark_response_shared`

## Reports

- `python -m tools.reports.plot_calibration_support`
- `python -m tools.reports.plot_eccentricity_fit_comparison`
- `python -m tools.reports.summarize_improvement_tests`
- `python -m tools.reports.summarize_overnight_four`

## Transfers

- `python -m tools.transfers.prepare_fast_transfers`
- `python -m tools.transfers.prepare_ngc3201_bright_retry`
- `python -m tools.transfers.prepare_review_transfers`
- `python -m tools.transfers.prepare_transfer_nine`
