"""Check summary identities in the paired cytometry aggregate archive.

Usage: python verify_results.py Cytometry_Part_A_aggregates.zip
Requires Python 3, numpy and pandas. Reads the archive and prints results to
standard output. No records are extracted. These checks cannot validate gate
placement, recover individual observations or authenticate the analysis date.
"""

import argparse
import hashlib
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd


ENDPOINT = ["cohort", "parent", "marker_A", "marker_B"]
QUERY = ENDPOINT + ["denominator"]
METHOD = QUERY + ["partition"]
ARM = ["design", "percent_joint"]
PRIMARY = "endpoint_specific_concordant_pairs"
PARENT = "parent_count"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def equal(a, b):
    """Allow only text-to-float rounding. Matching undefined ratios are valid."""
    np.testing.assert_allclose(a, b, atol=1e-9, rtol=1e-10, equal_nan=True)


def match(left, right, keys, fields):
    """Attach a unique reference row to every input row without dropping data."""
    ref = right[keys + fields].rename(columns={k: k + "_ref" for k in fields})
    return left.merge(ref, on=keys, how="left", validate="many_to_one")


def show(title, data, fields):
    print("\n" + title)
    print(data[fields.split()].to_string(index=False, float_format=lambda v: f"{v:.3f}"))


def check_inventory(inv, qc):
    inv_rows = inv[inv.section == "paired cohort"]
    counts = inv_rows.pivot(index="cohort", columns="metric", values="value").astype(int)
    splits = inv[inv.section == "R1 split"].pivot(
        index="cohort", columns="metric", values="value").astype(int)
    equal(splits.first_visits + splits.repeats_QC_only, splits.all_visits)
    equal(splits.all_visits.sum(), counts.loc["R1", "specimens"])
    equal(splits.first_visits.sum(), counts.loc["R1", "scored_donors"])
    equal(counts.specimens, counts.unique_donors + counts.repeat_visits)
    equal(counts.paired_specimens, counts.specimens)
    equal(counts.event_verified_plots, counts.specimens * 12)
    equal(counts.scored_plots, counts.scored_donors * 12)
    equal(inv.loc[inv.section == "losses", "value"].astype(int), 0)
    equal(qc.valid, qc.checked)
    equal(qc[["invalid", "missing", "ambiguous"]], 0)
    cd3 = qc[qc.row_type == "CD3"]
    equal(cd3.cd3_reported_sum, cd3.cd3_fcs_sum)
    equal(cd3.cd3_fcs_nonzero_differences, 0)
    equal(cd3.cd3_reported_sum.sum(), counts.cd3_events.sum())
    plots = qc[qc.row_type == "plot"]
    equal(plots.reported_parent_sum, plots.replayed_parent_sum)
    equal(plots.reported_parent_sum, plots[["sum_pp", "sum_pn", "sum_np", "sum_nn"]].sum(axis=1))
    equal(plots.filter(regex="^replay_mismatches_"), 0)
    equal(plots[["parent_nonzero_differences", "nonclosing_tables",
                 "no_quadrant_events", "multiple_quadrant_events"]], 0)
    equal(plots.checked.sum(), counts.event_verified_plots.sum())
    equal(plots.loc[plots.visit == "first", "checked"].sum(), counts.scored_plots.sum())
    equal(qc.loc[qc.row_type == "paired_endpoint", "complete_case_loss"], 0)
    markers = qc[qc.row_type == "marker"]
    equal(markers.nonzero_differences.sum(), counts.different_counts.sum())
    equal(markers.max_absolute_difference.max(), counts.max_absolute_count_difference.max())
    print("Recorded plot replays including repeats", counts.event_verified_plots.sum())
    print("First-visit plots scored", counts.scored_plots.sum())
    print("Different marker counts across plots", counts.different_counts.sum(),
          "of", counts.marker_comparisons.sum())
    return {**splits.first_visits.to_dict(), **counts.scored_donors.drop("R1").to_dict()}


def check_exact(s, p, donors):
    equal(s.donors, s.cohort.map(donors))
    equal(s.eligible_pairs, s.donors * (s.donors - 1) // 2)
    equal(s.eligible_pairs, s.same_order + s.measured_reversals + s.measured_ties)
    equal(s.same_order, s.exact_resolved + s.higher_zero_lower + s.positive_lower_but_overlap)
    equal(s.same_order, s.exact_resolved + s.neither_separates +
          s.only_lx_separates + s.only_navios_separates)
    equal(s.D, s.exact_resolved / s.same_order)
    equal(s.exact_wrong, 0)
    equal(s.exact_abstentions, s.eligible_pairs - s.exact_resolved)
    base = s[s.partition == "none"]
    equal(base.eligible_pairs, base.independence_correct +
          base.independence_unsupported_by_both + base.independence_abstentions)
    check((base.independence_opposite_concordant <= base.independence_unsupported_by_both).all(),
          "Opposite-direction claims exceed all unsupported claims")
    x = match(s, base, QUERY, ["exact_resolved", "mean_exact_width_pp"])
    equal(x.exact_delta_vs_no_strata, x.exact_resolved - x.exact_resolved_ref)
    equal(x.exact_width_delta_vs_no_strata_pp, x.mean_exact_width_pp - x.mean_exact_width_pp_ref)
    check((x.exact_delta_vs_no_strata >= 0).all(), "An exact partition lost an ordering")
    equal(p.donors, p.cohort.map(donors))
    equal(p.rate_27_28, p.resolved_27_28 / p.total_27_28)
    equal(p.rate_57_PD1, p.resolved_57_PD1 / p.total_57_PD1)
    equal(p.difference_pp, 100 * (p.rate_27_28 - p.rate_57_PD1))
    selected = (p.cohort == "R2") & (p.denominator == PARENT) & (p.comparison == PRIMARY)
    check(selected.sum() == 1 and selected.equals(p.is_primary), "Unexpected primary row")
    for a, b, suffix in [("CD27", "CD28", "27_28"), ("CD57", "PD1", "57_PD1")]:
        target = base[(base.marker_A == a) & (base.marker_B == b)]
        x = match(p, target, ["cohort", "parent", "denominator"], ["same_order", "exact_resolved"])
        expected = np.select([x.comparison == PRIMARY, x.comparison == "all_pairs"],
                             [x.same_order_ref, x.eligible_pairs], default=x.shared_concordant_pairs)
        equal(x["total_" + suffix], expected)
        full = x.comparison != "common_concordant_pairs"
        equal(x.loc[full, "resolved_" + suffix], x.loc[full, "exact_resolved_ref"])
    return base


def check_sensitivities(g, base):
    gaps = g[g.record_type.isin(["gap", "omit_flagged"])]
    equal(gaps.same_order + gaps.measured_reversals, gaps.pass_absolute_gap)
    equal(gaps.D, gaps.exact_resolved / gaps.same_order)
    zero = match(gaps[gaps.cut_pp == 0], base, QUERY, ["same_order", "exact_resolved"])
    equal(zero.same_order, zero.same_order_ref)
    equal(zero.exact_resolved, zero.exact_resolved_ref)
    x = g[g.record_type == "fixed_size"]
    equal(x.eligible_pairs, x.mean_correct + x.mean_wrong + x.mean_abstentions)
    equal(x.subsets, 100)
    d = g[g.record_type == "overlap_bound"]
    equal(d.remaining + d.delete_any_k, 52)
    # All upper success bounds for CD57/PD-1 are zero in R2.
    equal(d.success_upper_57_PD1, 0)
    equal(d.contrast_lower_pp, 100 * d.success_lower_27_28 /
          (d.success_lower_27_28 + d.failure_upper_27_28))
    equal(d.contrast_upper_pp, 100 * d.success_upper_27_28 /
          (d.success_upper_27_28 + d.failure_lower_27_28))
    print("R2 lower deletion bound through 14 donors, percentage points",
          d.loc[d.comparison == PRIMARY, "contrast_lower_pp"].min())
    show("R2 concordant CD8 pairs exceeding five percentage points on both workflows",
         gaps[(gaps.cohort == "R2") & (gaps.parent == "CD8") &
              (gaps.denominator == PARENT) & (gaps.cut_pp == 5)],
         "marker_A marker_B exact_resolved same_order D")


def check_masks(s, b, c):
    equal(b.masks, 30)
    equal(b.mean_correct + b.mean_wrong + b.mean_abstentions, b.eligible_pairs)
    equal(b.total_wrong, b.masks * b.mean_wrong)
    equal(b.correct_fraction_concordant, b.mean_correct / b.same_order)
    x = match(b, s, METHOD, ["same_order", "split_mean_correct", "joint_mean_correct"])
    equal(x.same_order, x.same_order_ref)
    equal(x.mean_delta_vs_split, x.mean_correct - x.split_mean_correct_ref)
    equal(x.mean_delta_vs_joint40, x.mean_correct - x.joint_mean_correct_ref)
    z = match(b, b[b.partition == "none"], QUERY + ARM, ["mean_correct"])
    equal(z.delta_vs_no_strata, z.mean_correct - z.mean_correct_ref)
    mid = b[b.design == "combined"]
    equal(mid.delta_vs_joint_only, mid.info_gain + mid.allocation_effect)
    equal(mid.delta_vs_joint_only, mid.gain_correct_pairs - mid.lost_correct_pairs)
    equal(mid.masks_better + mid.masks_equal + mid.masks_worse, mid.masks)
    for control, delta in [("joint_subset_alone", "delta_vs_joint_only"),
                           ("joint_at_combined_tail", "info_gain")]:
        x = match(mid, b[b.design == control], METHOD + ["percent_joint"], ["mean_correct"])
        equal(x[delta], x.mean_correct - x.mean_correct_ref)

    parents = b[b.denominator == PARENT]
    x = match(parents, s, METHOD, ["nonempty_strata"])
    x = match(x, c, ENDPOINT + ["partition"] + ARM, ["mean_width_parent_pp", "frames",
              "mask_families", "scalar_intervals_per_family", "empty_intersections"])
    equal(x.mean_width_pp, x.mean_width_parent_pp_ref)
    equal(x.frames_ref, 2 * x.donors)
    equal(x.masks, x.mask_families_ref)
    equal(x.empty_intersections, x.empty_intersections_ref)
    F, G = x.frames_ref, x.nonempty_strata_ref
    equal(x.scalar_intervals_per_family_ref, np.select(
        [x.design == "split", x.design.isin(["combined", "joint_at_combined_tail"])],
        [2 * G, 2 * G + F], default=F))
    equal(c.tail_probability, 0.05 / (2 * c.scalar_intervals_per_family))
    equal(c.intervals, c.frames * c.mask_families)
    equal(c.primitive_intervals, c.active_scalar_per_family * c.mask_families)
    equal(c.empirical_family_coverage, 1 - c.families_with_miss / c.mask_families)
    equal(c.primitive_family_coverage, 1 - c.primitive_miss_families / c.mask_families)
    # Exclude the diagnostic-only comparator and duplicate partition-specific controls.
    r = c[(c.cohort == "R2") & (c.partition == "none") & (c.design != "joint_at_combined_tail")]
    print("R2 unstratified interval misses", r.missed_intervals.sum(), "of", r.intervals.sum())
    print("R2 mask families with a miss", r.families_with_miss.sum(), "of", r.mask_families.sum())
    print("Any wrong interval claim", bool((b.total_wrong > 0).any()))
    print("Any empty intersection", bool((b.empty_intersections > 0).any()))
    return parents


def main(path):
    with zipfile.ZipFile(path) as z:
        check(z.testzip() is None, "ZIP integrity failure")
        digest = hashlib.sha256(z.read("PROTOCOL.md")).hexdigest()
        check(digest + "  PROTOCOL.md" == z.read("PROTOCOL.sha256").decode("ascii").strip(),
              "Public protocol digest mismatch")
        names = ["inventory", "gate_and_join_QC", "primary_contrast", "summary",
                 "sensitivity_summary", "bridge_summary", "interval_coverage"]
        inv, qc, p, s, g, b, c = [pd.read_csv(z.open(name + ".csv"),
            keep_default_na=False, na_values=[""]) for name in names]
    equal([len(t) for t in (inv, qc, p, s, g, b, c)], [105, 224, 30, 204, 561, 2244, 1122])
    donors = check_inventory(inv, qc)
    base = check_exact(s, p, donors)
    show("CD8 exact separate counts, specific concordance sets, percentage-point contrast",
         p[(p.comparison == PRIMARY) & (p.denominator == PARENT)],
         "cohort donors resolved_27_28 total_27_28 resolved_57_PD1 total_57_PD1 "
         "difference_pp loo_min_pp loo_max_pp jackknife_se_pp")
    show("R2 exact results and independence predictions",
         base[(base.cohort == "R2") & (base.denominator == PARENT)],
         "parent marker_A marker_B same_order exact_resolved exact_zero_lower "
         "independence_correct independence_opposite_concordant independence_unsupported_by_both")
    check_sensitivities(g, base)
    x = check_masks(s, b, c)
    mid = x[x.design == "combined"]
    tree = mid[(mid.cohort == "R2") & (mid.partition == "tree_depth2")]
    print("R2 partial overlaps with lower yield for the tree than for no strata",
          (tree.delta_vs_no_strata < 0).sum(), "of", len(tree))
    by_design = x.groupby(ENDPOINT + ["design"]).mean_correct.max().unstack()
    best = by_design.joint > by_design.drop(columns="joint").max(axis=1)
    print("Endpoint and cohort combinations led by direct 40% measurement",
          best.sum(), "of", len(best))
    cd8 = mid[(mid.parent == "CD8") & (mid.partition == "none")]
    show("R2 CD8 correct pair counts per mask and paired changes",
         cd8[cd8.cohort == "R2"], "marker_A marker_B percent_joint mean_correct "
         "info_gain allocation_effect delta_vs_joint_only")
    for pct, arm in cd8.groupby("percent_joint"):
        print(f"CD8 combined advantage at {pct}% overlap",
              (arm.delta_vs_joint_only > 0).sum(), "of", len(arm))
    print("\nAll aggregate consistency checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Original paired-study aggregate ZIP")
    main(parser.parse_args().archive)
