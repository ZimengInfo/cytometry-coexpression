Paired cytometry coexpression  |  Software 1.1.0  |  Manuscript 4.7
Identifying donor differences in T-cell phenotype frequencies
from archived flow cytometry quadrant tables

The code and aggregate outputs accompany a retrospective, exploratory study.
This archive contains an extension of the earlier paired-coexpression work.
For software 1.1.0, see ../CITATION.cff and the version-specific citation
in Zenodo. The DOI in Section 4 identifies the earlier replay, version 1.0.0.

1. Try the mathematics without any study files

Run all commands from the extracted folder containing this README.
Use Python 3.10 or later. This command uses only the standard library.

    python code/worked_example.py

The command constructs one admissible whole-event table for Figure 1 and
illustrates Sections S1 and S3. Under nesting, the synthetic X and Y records have
double-positive count bounds of 12 to 16 and 11 to 15. X minus Y ranges from
-3 to 5 percentage points for CD28+ CD57+ and from 7 to 15 for CD28- CD57+.
With k = 1 per record the second interval touches 5. A strict difference
above 5 can no longer be resolved. For X, admitting 19 double positives
requires at least seven events classified differently by the CD27 gates.

The interval function in code/core.py takes the integers N, b, d, x, y,
u, v in the order defined in the manuscript, followed by k. Use k = None
for marginal counts, k = 0 for nesting and a nonnegative integer for the
gate disagreement bound. Both tables must describe the same parent events. Equal
parent sizes or equal shared-marker totals alone cannot establish this
condition or justify nesting. The procedure determines bounds for a fixed
gated acquisition. It does not quantify population sampling uncertainty.

2. Recreate figures and supplementary tables from the packaged results

Use Matplotlib 3.7 or later for the plots. The supplementary table script
uses only the standard library. Leave all three ZIPs in results/ intact.

    python figures/plot_example.py --out plots
    python figures/plot_recovery.py results/Cytometry_Stage3B_aggregates.zip --out plots
    python figures/supplement_tables.py > tables.tex

The plot files are fig1.pdf, fig2.pdf and fig3.pdf. The figures use
descriptive method names. All plots use figures/print_style.py. Figure 1
imports the artificial tables from code/worked_example.py and the bounds
from code/core.py. Keep the code, figures and results directories together.
The optional --extra switch on each plot command adds an SVG with text as
outlines, a 600 dpi PNG and a 1200 dpi RGB TIFF. Pillow is used for TIFF
export. The reference plots used Python 3.12 and Matplotlib 3.10.8 with
DejaVu Sans. The optional 1200 dpi raster export uses more memory.

The TeX fragment contains Tables S1 through S8 and the intervening text
for inclusion in the supplement. It requires the supplement preamble.

Stage 3A provides the excess-disagreement sensitivity outputs by group.
Stage 3B provides geometry.csv for Table 1 and Table S1, recovery.csv for
Figure 2 and Table S2, and quadrant_pairs.csv for Table 2, Figure 3 and the
other paired analyses. Table S5 uses the Stage 3A group summaries.
Table S6 uses Stage 3B paired comparisons and the group sizes. Its lower bounds
follow from counting incident pairs, without fitting or resampling.
Table S7 uses recovery.csv and method_pairs.csv to compare the methods.
Table S8 uses Cytometry_StageB_aggregates.zip for the post hoc summaries
of phenotype composition and donor comparisons. The original Stage 3A
and 3B archives and analysis code are unchanged.
The reproduction commands below are for readers who wish to regenerate
the results. Routine use of the supplied summaries requires no reruns.

Definitions and original column names

The same parent events must underlie both tables within each acquisition.
The two gates for the shared marker may use different thresholds. A status
such as -+ means negative for the first target marker and positive for the
second. The two target markers are CD28/CD57 or CD27/PD-1. Historical
paths, identifiers, CSV headers, stored run summaries and published titles
are preserved. The following definitions apply to the Stage 3B tables.

M0  Marginal counts alone.
M1  Equal-threshold method. Stratify if compatible thresholds coincide.
M2  Nested-gate method. Use nesting if supported by gate definitions.
M3  Identical-membership benchmark. Stratify if positive sets coincide.
M4  Observed-disagreement benchmark. Use observed disagreement as a cap.
M1, M2 and M3 otherwise use M0 for that acquisition. M3 and M4 use
event-level classifications of the shared marker.

eligible              All unordered donor pairs in the analysis group.
delta_pp              Decision threshold in percentage points (pp).
measured_common       Pairs with a reference ordering for one quadrant.
measured_both         Pairs with a reference ordering for each of the two
                      quadrants. The two orderings may be opposite.
decisions             Pairs for which the method resolved the comparison.
wrong                 Resolved comparisons without the corresponding
                      reference ordering. Zero in the supplied results.
retained_pct          Recovery rate in the supplied results, calculated as
                      100 times decisions divided by measured_common.
yield_pct             100 times decisions divided by eligible.
first_only            Comparison resolved only for the first quadrant.
second_only           Comparison resolved only for the second quadrant.
paired_difference_pp  Paired recovery gap, calculated as 100 times
                      (first_only - second_only) divided by measured_both.
paired_gain_vs_M0_pp  Change in that gap relative to M0, in pp.
loo_difference_min_pp and loo_difference_max_pp
                      Limits of the single-donor deletion range of the gap.
median_width_pp       Median frequency interval width over the acquisitions
                      for the indicated group, parent and quadrant.

Reference orderings use the classifications obtained by reapplying the
archived gates to the same events. On both instruments the same donor must
have a frequency higher by strictly more than delta_pp. For a correct resolution,
the bounds must give that ordering on both instruments. A percentage or
gap with a zero denominator is undefined. Pair counts share donors. Deletion
ranges describe donor influence within the sample.

The column called eligible in the archived CSVs contains the number of all
possible donor pairs. The Eligible column in Table 2 instead corresponds
to measured_both. For the paired CD8 analysis in R2, use quadrant_pairs.csv
with shared CD27, first -+, second ++ and delta_pp zero. The denominator is
1,125. Add both to first_only or second_only for the two numerators. The
M0 row gives 37 and 10. The M2 row gives 591 and 14. The increase in their
difference is (591 - 37) - (14 - 10) = 550. Table S6 addresses only the
sign of this increase under donor deletions. The 1,270 denominator in
Figure 2A comes from measured_common in recovery.csv for -+ alone.

For the Stage 3A sensitivity analysis, median_failure_pct_added records
the median excess disagreement allowance at which an ordering gained over
M0 is first unresolved. This is the final column of Table S5. The unit
is percent of parent events, distinct from the percentage of donor pairs
whose comparisons are resolved.

3. Stage B follow-up using the saved Stage 3B results

This secondary, exploratory analysis covers all five groups, including R2.
In composition.csv the CD28-negative share of CD57-positive cells is
calculated within each donor before summarizing across donors. The other
CSVs use pairs with reference orderings for both CD57-positive phenotypes
at zero threshold, separately for each group and parent population.
pair_separation.csv describes measured differences and interval positions.
paired_contrasts.csv compares absolute differences within the same pair.
both_instruments.csv summarizes the frozen nested-gate decisions. See
code/METHODS.md for definitions, units and quantile conventions.

An example of a post hoc lower bound comes from R1 test CD4. Of 1,074
eligible pairs, 602 were resolved only for CD28+ CD57+ on the two-instrument
criterion (Table S4, second_only). The number with a larger absolute
measured difference for CD28- CD57+ was 581 on Navios and 537 on CytoFLEX LX
(paired_contrasts.csv, larger_neg). Two subsets of the same 1,074 pairs
must overlap by at least their combined size minus 1,074. Applying this
bound separately to the measured differences on each instrument gives
the minimum number of pairs meeting both conditions.

    Navios         602 + 581 - 1,074 = 109
    CytoFLEX LX    602 + 537 - 1,074 =  65

The aggregate counts do not give the exact intersections. The two sets
of pairs can overlap, so the lower bounds must be reported separately.

Optional reproduction from an existing, completed run_stage3b.py job
requires Python 3.10 or later, NumPy and the aligned event caches. Use the
existing job directory and a new output directory outside that job.

    python code/stage_b.py --job /private/completed_job --out /private/stage_b_output

The script reads private/private_freeze.json and events.json under the job
directory. If the caches moved, pass --events /private/events.json with
the updated paths. Keep code/METHODS.md beside code/stage_b.py. The script
uses the stored intervals and decisions and writes only the aggregate ZIP.
No earlier job, verification or gate reconstruction needs to be repeated.

4. Optional reconstruction from the original inputs

The plots, example and result tables above do not need this step. To start
from event files, first use the source dataset and earlier replay software.

    https://doi.org/10.5281/zenodo.17094078
    https://doi.org/10.5281/zenodo.25420957
    https://github.com/ZimengInfo/cytometry-coexpression/tree/paired-coexpression-v1.0.0/paired-coexpression

Follow the replay instructions for CORE and FORT stage 03-1, GATINGSETS,
patientdata and the GatingSet descriptor. Retain the replay environment
with NumPy and google.protobuf supporting message_factory.GetMessageClass.
Use the original first-visit rosters, integer count tables, archived gate
hierarchies and matching event caches. Keep private inputs and intermediate
outputs outside any shared directory.

For the standard layout the saved analysis/local directory contains the
following files and directories.

    input/0_*.pb
    gs_descriptor.bin
    FORT/FORT_counts.csv
    R1/R1_train_counts.csv
    R1/R1_validation_counts.csv
    R1/R1_test_counts.csv
    R2/R2_counts.csv
    FORT/events/
    R1/events/
    R2/events/

Replace the sample paths with local paths. Use a new job directory outside
the replay tree. The launcher freezes M0 to M2 in a separate process before
creating the event configuration for scoring.

    python code/run_stage3b.py --local /path/to/analysis/local --job /private/new_job

For custom paths, copy code/archive.example.json and code/events.example.json
to local JSON files. Edit the paths in the copies. Relative paths resolve
against each configuration file. Use these two commands in order in place
of the launcher.

    python code/predict.py /private/archive.json /private/new_predictions
    python code/evaluate.py /private/new_predictions /private/events.json

Inspect status.csv in the aggregate output for both freeze and evaluation
status. The private job includes donor-level intermediate results. Share
only the aggregate archive. For the earlier Stage 3A sensitivity calculations
use a fresh output file for each group, for example

    python code/gate_bridge.py R2 /path/to/analysis/local/R2/R2_counts.csv /private/R2_results.csv --events /path/to/analysis/local/R2/events

Group identifiers are FORT, R1_train, R1_validation, R1_test and R2.
The three R1 groups reference the same R1/events directory. The Stage 3A
analysis assumes nesting at zero allowance. Stage 3B independently checks
archived gate compatibility before using this restriction.

5. Provenance and credits

The input data are from Gunther Glehr and James A. Hutchinson, Cross-platform
cytometry benchmark data, Zenodo, version 1.0, DOI 10.5281/zenodo.17094078.
The source data are credited under CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/

The analysis selects first visits and two instruments, uses the archived
gates and counts, forms feasible intervals and aggregates comparisons.
The aggregate results and graphics are derived analyses. No source FCS
files, event labels, identities, donor linkage tables or gate hierarchies
are included. No endorsement by the original investigators is implied.

The article credits Runlin Hou and Zimeng Wang for software. The earlier
software record covers version 1.0.0. Software 1.1.0 includes the new
code and demonstration. No blanket software license is assigned here.
The replay uses the cytolib 2.16.0 format and the RProtoBufLib 2.13.1 schema.
The schema and compiled descriptor are obtained separately under upstream terms.
https://github.com/RGLab/cytolib/tree/939e51d8972c5ca5b8a4f016fc7e81cda0eed4df
https://github.com/RGLab/RProtoBufLib/blob/e3138e734c03913d742ebc6347c463a56afa9976/inst/include/GatingSet.proto
