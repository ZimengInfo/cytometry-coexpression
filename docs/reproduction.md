# Reproduction scope

## Bounded, nonbiological checks

Install the core as in the top-level README. Run the selected tests and `examples/synthetic_bounds.py` in a new external output directory. These exercise synthetic LP/analytic parity, exact small hypergeometric tails, budget allocation, source-only partition fixtures and label-free marginal correction. The synthetic fixtures do not establish biological performance.

The two visualization commands in the README re-render saved public aggregates. Their original calculations are retained; rendering metadata may differ. Neither command reads raw events, fits models, creates new masks or scores target events. Missing original renderers for `interval_widths.pdf` and `ranges_and_estimates.pdf` are a release gap, not replaced by the older `budget_widths`/`bound_widths` scripts.

## Original study drivers (not rerun here)

Each command supports `--help`. Actual scientific execution is outside packaging scope:

```sh
python experiments/bounds_v1/run_experiments.py --help
python experiments/bounds_v1/run_finite_frame.py --help
python experiments/bounds_v1/run_public_masking.py --help
python experiments/bounds_v2/run_extension.py --help
python experiments/confidence_budget/run_comparison.py --help
python experiments/partition_learning/run_study.py --help
```

The first two use their original fixed synthetic study protocols. Data-dependent drivers additionally require `--archive` pointing to the original prepared pilot archive, not a reconstructed manuscript-derived substitute. All drivers require a new `--output-dir` outside this release. The partition driver takes `fit`, `infer` or `evaluate`. Inference/evaluation can use `--models-dir` for an authorized existing original model set; `evaluate` additionally requires `--inference-dir` pointing to frozen inference outputs, while writing to a different new `--output-dir`. No such action was executed during packaging.

Source modules for public estimation retain their historical stage-specific namespaces. Data-access APIs require an explicit external prepared-data `root`; the multiquery protocol/prediction barriers still expect original frozen source/configuration identities. The portable code copy does not masquerade as an original sealed study root and cannot bypass those barriers. Historical per-event prepared data, native model artifacts and full execution orchestration are not bundled; a standalone raw-deposit-to-all-results replay has not been verified.

Generic local estimation cores are available, but clinical drivers, patient-linked configuration and numerical tables are withheld pending data/rights review. Missing private inputs are not replaced with synthetic efficacy data. The manuscript remains outside the candidate, and its inclusion would require a separate permissions review.

## Fixed records

Tables and scientific protocols were copied from the original complete scientific package. A separate historical executed bounds source is retained in `experiments/bounds_v1/panel_bounds_at_execution.py`; the installed bounds API uses the archive's documented validation-only update rejecting complex arrays before coercion. Valid real-input solver calculations were not changed by that archival update.

This package's import/path/CLI adaptations do not change scientific thresholds, seeds, confidence allocations or optimization recipes. Private author-facing transfer and source maps identify the original bytes and all adaptations. Scientific study outputs are copied, not recomputed; only selected synthetic unit fixtures and saved-table rendering are exercised.
