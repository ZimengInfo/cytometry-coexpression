# Stage B | Composition, donor differences and interval separation

This follow-up is secondary and exploratory for every group, including R2. FORT informed phenotype selection. The existing CD8 and CD4 analyses are reported separately. No pooling, threshold selection, significance tests, clinical classifications, independence assumptions or generalization to other laboratories. No new model or re-analysis of gate geometry.

## Scope and inputs

Use the existing 3B.1 first-visit freeze, the CD27 link only, and the two CD57-positive quadrants. Read the stored M2 bounds and strict (delta = 0 percentage points) M2 decisions unchanged. Use the frozen sample order, alternating Navios then CytoFLEX LX, and unordered pairs in the saved combination order. Navios and LX are measured separately. No event correspondence across instruments is assumed.

The standard Stage 3B job saved aggregates, bounds and decisions but did not persist the per-acquisition direct target counts. Use a pre-existing, correctly keyed count file if available. Otherwise take the two counts once from the already aligned cache for each parent. In the Stage 3B encoding, bit 0 of y0 is CD28 positivity and bit 1 of y1 is CD57 positivity. The number of events positive for both is the positive numerator. Subtract it from the CD57-positive count for the negative numerator. Use no other array. The reference counts are for description and eligibility only.

## Populations and units

In each of FORT, R1 training, R1 validation, R1 test and R2, retain the first-visit donor roster from the freeze. Each CD4 or CD8 parent is the denominator for both phenotype frequencies. Negative means CD28-negative CD57-positive. Positive means CD28-positive CD57-positive. The corresponding file labels are neg and pos. Report donor-level percentages on a 0 to 100 scale. Report differences and widths in percentage points (pp). Quantiles are unweighted, with linear interpolation at (n-1)p (type 7). A blank summary denotes an undefined quantity. The suffix _n gives its contributing count. No individual records, keys, masks or pair-level values are exported.

## Files

- composition.csv (20 rows). For each group, parent and instrument, use all first visits. Give the quartiles of each phenotype frequency and total CD57-positive frequency in the parent. The conditional CD28-negative percentage among CD57-positive cells is 100 times the negative numerator divided by the sum of the two numerators. Only this conditional statistic excludes zero-CD57 denominators. Their number appears in zero_CD57pos. Nested interval width is 100(U-L)/N for one acquisition and is common to the two quadrants.
- pair_separation.csv (40 rows). Summarize each phenotype in the paired comparison set below for each instrument. Report the absolute measured frequency difference, the half-width of the interval for the difference, the ratio of those quantities, the absolute midpoint of that interval and its lower endpoint when oriented to the observed higher donor. Use the exact intervals already saved. The ratio is dimensionless. Omit undefined ratios at zero half-width only, with their count recorded.
- paired_contrasts.csv (20 rows). Compare the two absolute measured differences within each pair on each instrument. Count how often the negative phenotype has a larger, equal or smaller absolute difference. Give quartiles of the paired difference in these absolute differences (negative minus positive), the absolute difference in total CD57-positive frequency, and the count with the same direction for both phenotypes. A median of paired differences can differ from a difference of medians.
- both_instruments.csv (20 rows). Use the stored strict M2 decisions on that paired set. Report eligible pairs, resolved pairs, the percentage resolved and quartiles of the smaller of the two oriented lower endpoints. This is a descriptive summary of frozen comparisons.
- SUMMARY.md presents a subset of these results. This specification accompanies the returned archive.

## Common pair set and geometric interpretation

Within one group and parent, include an unordered donor pair only if, for each phenotype separately, the event-level frequencies identify a strictly higher donor in the same direction on both instruments. The higher donor may differ between phenotypes. Strict comparisons use integer cross-products. Do not condition on a resolved M2 comparison, and do not select different pairs by instrument. Do not compare percentages across the two parents as though their denominators were identical.

For a pair i,j, define the interval for i minus j as [a,b] = [100(Li/Ni - Uj/Nj), 100(Ui/Ni - Lj/Nj)]. Write w = (b-a)/2 and m = (b+a)/2. The measured difference D comes from the direct reference counts. abs_diff_over_half_width is |D|/w, a descriptive comparison of the measured difference and the uncertainty about the difference. It is not a decision rule. The oriented lower endpoint is a when D is positive and -b when D is negative. Positive values indicate strict interval separation in the measured direction, zero indicates touching, negative values indicate overlap or inclusion of zero under valid bounds. Only the stored calls supply the resolution counts. No new decisions are fitted. A zero-width interval contributes to all defined quantities.

An abundant phenotype need not vary greatly between donors. A large measured difference alone does not determine where its interval lies. Summarize composition, separation and the geometry independently. Report weak, reversed or mixed patterns. No biological mechanism or instrument interchangeability follows from these summaries. Pair observations share donors. IQRs describe these records, not sampling uncertainty.
