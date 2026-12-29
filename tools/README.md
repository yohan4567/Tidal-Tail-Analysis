# Research utilities

Run these modules from the repository root. For example, `python -m tools.benchmarks.benchmark_batch --help`. Use `--help` to check required inputs where supported. The two summary jobs read fixed historical paths in `outputs/` and write reports there.

## Validation

- `python -m tools.validation.audit_experiment`
- `python -m tools.validation.audit_missing_donors`
- `python -m tools.validation.check_population_cmd`
- `python -m tools.validation.compare_models`
- `python -m tools.validation.dense_convergence`
- `python -m tools.validation.finalize_joint_validation`
- `python -m tools.validation.validate_response`
- `python -m tools.validation.validate_tail`

## Benchmarks

- `python -m tools.benchmarks.benchmark_batch`
- `python -m tools.benchmarks.benchmark_response_shared`

## Reports

- `python -m tools.reports.consolidate_completed_results`
- `python -m tools.reports.consolidate_returned_scores`
- `python -m tools.reports.plot_calibration_support`
- `python -m tools.reports.plot_eccentricity_fit_comparison`
- `python -m tools.reports.plot_mlr_parameters`
- `python -m tools.reports.plot_selected_mlr`
- `python -m tools.reports.refresh_cluster_progress`
- `python -m tools.reports.summarize_improvement_tests`
- `python -m tools.reports.summarize_overnight_four`

## Transfers

- `python -m tools.transfers.prepare_fast_transfers`
- `python -m tools.transfers.prepare_ngc3201_bright_retry`
- `python -m tools.transfers.prepare_review_transfers`
- `python -m tools.transfers.prepare_transfer_nine`
