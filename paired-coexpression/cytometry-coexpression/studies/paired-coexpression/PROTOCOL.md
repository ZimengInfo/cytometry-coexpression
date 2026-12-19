# Paired coexpression: analysis protocol

This is a public description of the frozen computation, not the original plan or a new preregistration. The historical protocol, version ledger and retrospective seal are identified by their original digests in `../../replay/frozen.json`. For attribution see [Data provenance](../../DATA_PROVENANCE.md).

### File inventory and selection

| Original file in the data directory | Scope and use |
|---|---|
| `patientdata.7z` | Study-scoped metadata. Read `pheno/{FORT,R1,R2}_pheno_processed.csv` (one per study), `pheno/pheno_full_processed.csv` restricted to the three studies and `pheno/R1_pheno_first_processed.csv`. |
| `FORT.03-1-gatedCD3.7z` | Published stage 03-1 CD3 FCS and count exports. Select FORT, Navios and CytoFLEX LX only. |
| `CORE.03-1-gatedCD3.7z` | Corresponding R1 and R2 files for those instruments. |
| `GATINGSETS.7z` | Matched `panel.manualcomp` workflows only. Verify the GatingSet format, hierarchy, axis identities and rectangular gates for each selected acquisition. |

Archive inventories count **all** archive members. Acquisition checks count only the selected FCS and corresponding `.gs`, `.pb` and `.h5` members. Do not equate these two inventories. FORT and Navios records have 14 parameters; R1/R2 LX has 16. Match study, donor, specimen, instrument and workflow. Check `$PnN` and `$PnS`, not a guessed channel position. The matched HDF5 scaffolds have no event columns and saved indices do not supply membership. Use the actual 03-1 FCS and the saved rectangles. Do not compensate, normalize or transform the values again. Closed lower and upper boundaries and recorded axis order are preserved.

Use `sample`, `pop`, `count` from each of the six `<cohort>/<instrument>/counts_percent_MFI.csv` exports. Validate 27 of 49 recorded paths: `/Singlets/CD45+/CD3+`, its `CD4+` and `CD8+` children, and 24 signed child paths. For each parent use `CD27/CD28`, `CD57/CD27` and `CD57/PD1` in that order, with signs `++`, `+-`, `-+`, `--` (first marker then second). Child labels include the lineage, e.g. `CD8+ CD27+ CD28+`. Compare exported totals to FCS CD3, gated parent and the four **independently replayed** quadrant counts. Check parent nesting, no CD4/CD8 overlap and exactly one quadrant per parent event. Counts are extracted from the author exports; event memberships are replayed, not inferred to fit those totals. Gates on different plots are not harmonized. A plot here is one visit × instrument × parent × marker pair, not a rendered figure.

### Study roles and visits

| Analysis group | First records | Paired visits audited | Repeat donors | Observed repeat-roster rows | Skipped ordinal in repeat roster¹ |
|---|---:|---:|---:|---:|---:|
| FORT | 14 | 14 | — | — | — |
| R1 training | 50 | 75 | 16 | 41 | 1 |
| R1 validation | 50 | 96 | 24 | 70 | 0 |
| R1 test | 53 | 83 | 20 | 50 | 1 |
| R2 | 52 | 52 | — | — | — |

¹ Number of donors with a gap in recorded ordinal sequence. Keep the official first visit, cross-check ordered `presentation_n` and strictly increasing recorded `DATE`, verify split stability and both instruments, and use the earliest and latest **observed** visits for repeats. No imputation or reassignment to an adjacent visit. Intermediate observations establish chronology; they are not additional independent donors. Primary analyses use only first visits. The R1 split labels are not separate confirmatory claims.

The inspected FORT pilot motivated the original contrast. R1 was development, including the test split. R2 was a same-site retrospective comparison. The source paper reports possible participant overlap of FORT with R1/R2; study-prefixed records do not establish distinct people across studies. The original R2 role is preserved, but the present reproduction is retrospective. All follow-ups are secondary and exploratory. No score was used to choose a donor, gate, cutoff, partition or confidence allocation.

## Frozen computation

**Complete-table estimand.** For parent size `N`, margins `A = ++ + +-`, `B = ++ + -+` and double-positive count `Q`, exact feasible counts run from `max(0,A+B-N)` to `min(A,B)`. The primary denominator is the parent. CD3 sensitivity changes the divisor, not the gated count or sampling frame. A common claim requires strict separation in the same direction on both instruments. Ties on either instrument and measured reversals are separate from concordance. `D` is correct established orders divided by observed strictly concordant pairs. No denominator means undefined, not zero. Delete one donor and both instrument records together for the sensitivity range and jackknife. The originally specified FORT flagged-record sensitivity and the unknown-overlap deletion bounds are separate from the unchanged primary sample.

**Fitted rules.** Use only R1 training first-visit events, separately by parent and instrument. Inputs are float32 CD45, CD3, CD4, CD8, CCR7 and CD45RA in that order. The four-state response is `2*I(A+) + I(B+)`. Recreate 12 entropy trees with `max_depth=6`, `min_samples_leaf=500`, `random_state=20261102`; deploy only through depth 2 with equality routed left. Linear 25/50/75% CD45 and CCR7 cuts assign equality to the lower bin. The single-marker CCR7 control is not a selected replacement. Check training keys, learned structure, cut values and event fingerprints against the frozen locks before R2. No fitted-partition evaluation on its training group.

**Masks and intervals.** Preserve row and endpoint order. For each finite parent, use `floor(0.4*N)` events per marker. The split design uses disjoint samples. For 5, 10 and 20% overlap, replace `floor(p*N/100)` events in the second sample with that many shared first-sample events. Compare combined evidence to the identical joint subset, not an independently redrawn subset. Joint 40% uses the first set for both. Keep the original hypergeometric inversion and family alpha 0.05 per endpoint, design, method and mask over both instruments. With `F` frames and `G` nonempty strata in total, the tail is `0.05/(2*M)` with `M = 2G` for split, `2G+F` for combined and `F` for a direct subset or joint measurement. The 30 masks are not independent studies.

| Random stream (NumPy `default_rng`) | Fixed use |
|---|---|
| `s = 20261218` | Base within-quadrant sampling in original runner order |
| `s+1` | Partial-overlap draws |
| `[s+2, endpoint_index]` | Conditional allocation to the CD45 × tree refinement |
| `s+3` | Original R2 size sensitivity only: 100 subsets of 14 with fixed masks and rebudgeted intervals |
| `[s+4, endpoint_index]` | Further CCR7 refinement |

Endpoint indices are 0–5: CD4 then CD8, each in the marker-pair order above. Partition comparisons share a latent draw within plot/design. Reconstruct counts conditionally without replacement; do not require an event-by-event mask to be shared across different plots. The validated objects are sampled exposures, intervals and downstream outputs, not unique hidden event identities. The frozen pilot ledger covers 13 original intermediate tables per group. The saved branch requires the ordered counts, bridge bounds and complete R1 repeat triplets; it does not infer source rules from summary statistics.

**Stage 1.** Maintain equal allocation versus 80% of the error budget to the direct joint interval, each with original constraints or additional shared-quadrant constraints. Compare all four against the same joint subset. With shared counts `j++`, `j+-`, `j-+`, `j--`, the strengthened lower and upper counts are `max(LQ,j++,LA+LB-N+j--)` and `min(UQ,UA-j+-,UB-j-+)`, where the `L` and `U` terms are the relevant interval endpoints. An empty intersection is flagged, not silently repaired.

**Stages 2A–2C.** Keep all six targets and the strict `> 0, 1, 2, 5` percentage-point (pp) grid. These are not clinical cutoffs. Stage 2A uses exact parent counts and separate half-up nearest 0.1 and 1 pp reports, with a clipped closed half-unit uncertainty interval and no disclosed parent size in the rounded scenarios. For independence, `A*B/N` predicts a count only under an association assumption; distinguish forced and additional decisions at exact zero. Donor influence uses exact counts, including all pairs and the original source-only and opposing-decision subsets. Stage 2B uses exact within-donor latest minus earliest. Stage 2C first recovers both paired tables for each split, then uses every ordered off-diagonal latest-versus-earliest pairing, retaining the two instruments together. No pairing crosses a split.
