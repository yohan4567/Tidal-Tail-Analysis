# Analysis code

Start commands in the [repository root](../README.md). The main launchers there forward to the corresponding files here. Run a specialized command with `python src/<filename>.py --help`.

| Task | Modules |
| --- | --- |
| Prepare observations | [Pipeline](run_pipeline.py), [external selector](selection_bridge.py), [Gaia inputs](selection_model.py) |
| Simulate tails | [Particle spray](stream_model.py), [dynamics](dynamics.py), [mass history](mass_evolution.py), [integration batches](batch_dynamics.py) |
| Model observable populations | [Populations](population_model.py), [measured mass functions](empirical_population.py), [CMC calibration](cmc_calibration.py), [Gaia response](response_model.py) |
| Test CMC escape slopes | [Snapshot cache](cmc_snapshot_cache.py), [estimators](cmc_transfer.py), [16-cluster study](cmc_transfer_study.py), [instructions](../docs/methods/CMC_TRANSFER_16.md) |
| Estimate mass loss | [Joint grid](run_joint_study.py), [adaptive search](adaptive_rates.py), [likelihoods](likelihood_comparison.py), [recovery checks](adaptive_checks.py) |
| Run a survey | [Preparation](run_remaining_survey.py), [queue](run_deadline_queue.py), [priority jobs](run_priority_model.py) |
| Transfer a study | [Package export and execution](portable_cluster.py), [verification](validate_transfer_package.py) |

## Paths and reproducibility

[Project paths](project_paths.py) separates the source directory from the working data directory. A new study uses the repository's `configs/` and `outputs/`. A frozen job uses its self-contained copy of the code and configuration. Keep the original code and manifests together when resuming a job.

Some repair and queue scripts are tailored to historical input sets. Check their [operation guides](../docs/README.md#batch-runs-and-transfers) before running them. For plotting, audits and benchmarks use the [research utilities](../tools/README.md).
