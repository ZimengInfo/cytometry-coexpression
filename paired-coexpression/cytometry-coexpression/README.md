# What do separate marker counts establish?

Compare possible double-positive frequencies with measured joint frequencies on paired Navios and CytoFLEX LX records. Follow-up analyses of partial overlap, rounding and repeat visits are exploratory.

Start with [Reproducibility](REPRODUCIBILITY.md). The [protocol](studies/paired-coexpression/PROTOCOL.md) specifies the cohorts, estimands, gates and sampling designs. [Data provenance](DATA_PROVENANCE.md) lists the original data and checksums.

## Count calculator

From this folder, compare two artificial specimens with Python 3.12. Enter the parent count and two marginal counts for X, then for Y. The second set of six numbers gives the corresponding counts on another instrument.

```sh
python -B studies/paired-coexpression/analysis/compare_counts.py 1000 880 840 1000 500 700 --second 1000 870 810 1000 500 700 --delta 15
```

Both instruments establish a strict gap above 15 percentage points. The limiting gap is 18 percentage points. The example contributes no observations to the empirical results.
