# Cytometry coexpression

Can a flow cytometry report tell us which donor had a higher phenotype frequency when the report omits that phenotype? The answer depends on which cells were measured together and which counts and gate definitions were saved.

## Archived quadrant tables

[Software 1.1.0](paired-coexpression/README.md) · [Worked example and methods](paired-coexpression/quadrant-tables/README.txt) · [Aggregate results](paired-coexpression/quadrant-tables/results/)

For *Identifying donor differences in T-cell phenotype frequencies from archived flow cytometry quadrant tables*, use `paired-coexpression/quadrant-tables/`. The two tables must describe the same parent events within each acquisition. The software bounds the unreported count and tests whether both instruments support the same donor ordering. The three figures and eight supplementary tables can be generated from the bundled example and summaries.

## Paired instruments and repeat visits

[Earlier study guide](paired-coexpression/README.md#earlier-study-of-donors-and-visits) · [Reproduce figures and tables](paired-coexpression/cytometry-coexpression/REPRODUCIBILITY.md) · [Data and attribution](paired-coexpression/cytometry-coexpression/DATA_PROVENANCE.md)

The paired study asks when separate counts establish which specimen has the higher double-positive frequency and whether a minimum difference holds on both instruments. Its figures and tables can be generated from the bundled summaries and one synthetic example. Full reconstruction starts from published CD3-gated acquisitions. This study has its own software environments and [notices](paired-coexpression/THIRD_PARTY_NOTICES.md).

## Incomplete-panel cytometry

The remaining instructions on this page apply to the earlier incomplete-panel study.

Research code for **Measurement-supported bounds and reference-assisted estimates for incomplete flow-cytometry panels**.

When two markers are measured on different cells, their individual frequencies do not tell us how many cells are positive for both. This project studies what can still be learned from those incomplete measurements, and what additional assumptions are needed to make a prediction.

### What the framework does

The framework keeps two outputs separate:

| Output | Question it answers |
| --- | --- |
| **Measurement-supported bounds** | What range of phenotype frequencies is compatible with the target measurements and the specified sampling model? |
| **Reference-assisted estimates** | What frequency is predicted when an association learned from jointly measured reference specimens is applied to the target? |

Markers shared across panels can be used to group similar cells. Reference specimens may help define those groups without requiring their co-expression frequencies to hold in the target specimen. Using reference co-expression to select a point estimate is a separate modelling choice.

The code includes full-state and sparse bounds calculations, sampling-aware count constraints, common-marker stratification, reference-assisted estimation, and the controlled comparisons reported in the manuscript. The partition-learning extension is included as an exploratory study, not as the primary procedure.

### Quick start

Use an activated **Python 3.13** environment and run the following commands from the repository root:

```sh
python -m pip install ".[test]"
python examples/synthetic_bounds.py --output-dir ../ipc-outputs/synthetic
python -m pytest -q -p no:cacheprovider
```

The synthetic example runs on a CPU and needs no cytometry files. It uses a small constructed distribution to compare the full-state and query-aware solvers. It is a demonstration of the computation, not a biological experiment.

Choose a new output directory for each run. The scripts keep generated outputs outside the repository so that saved reference results are not overwritten. Use `--help` to inspect a script's options.

The core installation does not install PyTorch or scvi-tools. Optional generative-model comparisons have separate environment requirements described in [environments/README.md](environments/README.md).

### Reproduce the figures

The two main result figures can be rendered directly from the included aggregate tables:

```sh
python visualization/bounds_figures.py --output-dir ../ipc-outputs/main-figures
```

This writes `interval_widths` and `ranges_and_estimates` in PDF, SVG, and PNG formats. It checks the archived input hashes and displayed values before plotting. No event data, model training, or new bound calculations are needed.

The other saved-table plots use:

```sh
python visualization/public_estimator_figures.py --results-dir results/reference/public --output-dir ../ipc-outputs/public-estimators
python visualization/paired_width_difference.py --results-dir results/reference/budget_comparison_v1 --output-dir ../ipc-outputs/paired-widths
```

Editable sources for the two conceptual diagrams are in `visualization/diagrams/`. Open the `.drawio` files in draw.io to revise the diagrams.

See [figure reproduction](docs/figure_reproduction.md) for the exact inputs and display conventions. Re-rendering a saved table reproduces a figure, not the experiment that generated the table. Instructions for data-dependent analyses are in [reproduction](docs/reproduction.md).

### Repository guide

| Directory | Contents |
| --- | --- |
| `src/incomplete_panel_cytometry/` | Bounds, sampling, estimation, and comparator implementations |
| `examples/` | A small synthetic example to start with |
| `experiments/` | Drivers for the studies described in the manuscript |
| `tests/` | Synthetic fixtures and implementation checks |
| `visualization/` | Plotting scripts and editable diagrams |
| `results/reference/` | Saved synthetic and public-data aggregate results |
| `data/` | Public-data sources and access instructions |
| `environments/` | Environment specifications for core and optional workflows |
| `docs/` | Reproduction instructions and methodological assumptions |

### Data and interpretation

Public data should be obtained from the original source described in [data/README.md](data/README.md). Raw cytometry archives are not bundled here. Clinical event data and clinical result tables are also excluded, so the repository alone does not reproduce the restricted clinical analyses.

The public masking experiments hide selected measurements in otherwise complete acquisitions. They test inference under a controlled observation design; they do not establish that physical tubes, fluorochromes, instruments, or laboratories are interchangeable. Acquisition IDs are not verified independent-patient IDs, and repeated masks are technical repetitions.

Bounds depend on the specified observation model and fixed phenotype definition. A reference-assisted estimate is a prediction, not a newly measured cell population. The software is intended for methodological research, not clinical diagnosis.

See [methods and limits](docs/methods_and_limits.md) and [reproduction status](docs/reproduction_status.md) for details.

### Manuscript, citation, and license

Associated manuscript: *Measurement-supported bounds and reference-assisted estimates for incomplete flow-cytometry panels*.

The incomplete-panel study has no separate release yet. Software-contributor metadata, a versioned citation, and the project license remain to be finalized. No open-source license has yet been assigned. Third-party notices are listed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
