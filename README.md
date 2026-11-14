# Incomplete-panel cytometry

Local source-code candidate for **Measurement-supported bounds and reference-assisted estimates for incomplete flow-cytometry panels**.

**Unreleased and incomplete for publication.** Original source for the current `interval_widths` and `ranges_and_estimates` figures has not been recovered. No replacement renderer or scientific method has been invented. A software license and confirmed software-contributor citation remain subject to rights-holder approval; no software LICENSE or CITATION.cff is asserted. `0.0.0.dev0` is only an unreleased packaging identifier, not a published version.

## Core CPU installation

Use a separate environment with Python 3.13. Install from this directory:

```sh
python -m pip install ".[test]"
python -m pytest -q -p no:cacheprovider
python examples/synthetic_bounds.py --help
python examples/synthetic_bounds.py --output-dir /path/to/NEW/synthetic-output
```

Replace illustrative external paths with your own. Outputs must be new directories outside this release. The example uses only a fixed four-state constructed distribution and compares the original full-state and query-aware solvers. It neither reads biological events nor fits an estimator.

## Saved-table visualizations

```sh
python visualization/public_estimator_figures.py --help
python visualization/public_estimator_figures.py --results-dir results/reference/public --output-dir /path/to/NEW/public-plots
python visualization/paired_width_difference.py --help
python visualization/paired_width_difference.py --results-dir results/reference/budget_comparison_v1 --output-dir /path/to/NEW/paired-plot
```

These retain the relevant original plotting sections, excluding clinical outputs. Public contrasts and the post-hoc illustrative subgroup display use the complete saved public tables. The paired-width plot uses every mask in its declared depth-two comparison. Replotting is not model retraining or raw-event reproduction. The other two current plotting sources remain missing.

## Contents and limits

- `src/`: recovered bounds, finite-frame inversion, stratified/budget programs, exploratory source-only partition learning, generic local estimation cores, and separately named historical public comparator variants.
- `tests/`: selected original synthetic fixtures plus packaging output safety.
- `experiments/`: original controlled-study drivers with import, path and explicit-output adaptations. They require the original input artifacts for data-dependent execution. Their scientific studies were **not rerun** in packaging.
- `results/reference/`: copied synthetic/public aggregate records and small public-source partition JSON, including adverse results. Clinical patient-level/aggregate records, raw events, per-event predictions and native neural weights are not included.
- `data/README.md`: original public input and checksum, access restrictions and absent artifacts.
- [Reproduction](docs/reproduction.md), [methods and limits](docs/methods_and_limits.md), [dependency notices](THIRD_PARTY_NOTICES.md).

Public generative-model reproduction is optional and was not exercised in the isolated CPU environment. See `environments/README.md`; core installation does not install PyTorch/scvi-tools. Acquisition identifiers do not establish independent patients. The patient-held-out benchmark remains blocked on authoritative donor/specimen linkage.

The manuscript, publisher templates, internal transfer records, review logs, raw archives, clinical outputs and historical environments are intentionally outside this candidate. No remote repository or deposit is implied.
