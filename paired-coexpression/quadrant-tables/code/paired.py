"""Matched comparison of recoverability for each pair of signed quadrants.

Only aggregate rows leave this module. The caller supplies separately frozen
decisions and event-derived reference directions in the same donor-pair order.
"""
from itertools import combinations
from math import fsum, sqrt

_SIGNS = ("-+", "++", "+-", "--")
_MARKERS = {"CD27": ("CD28", "CD57"), "CD57": ("CD27", "PD1")}


def _check(n, reference, decisions):
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("Expected at least two donors")
    length = n * (n - 1) // 2
    for name, table in (("reference", reference), ("decisions", decisions)):
        if set(table) != set(_SIGNS):
            raise ValueError(f"Expected four signed quadrants in {name}")
        for value in table.values():
            if not isinstance(value, str) or len(value) != length or set(value) - set("+-0"):
                raise ValueError(f"Invalid pair order vector in {name}")
    # Reject wrong directions, ties and shortfalls before selecting a denominator.
    for q in _SIGNS:
        if any(c != "0" and c != r for c, r in zip(decisions[q], reference[q])):
            raise ValueError("A nonzero decision lacks the same qualifying measured direction")


def paired_rows(group: str, parent: str, shared: str, delta: int, method: str,
                n: int, reference: dict[str, str], decisions: dict[str, str]):
    """Yield six unordered pairs of quadrants with -+ versus ++ first.

    Input values are strings ordered by combinations(range(n), 2). Each sign
    (+ or -) means both instruments exceeded delta in a common direction for
    that phenotype. A 0 means no such observed or established direction.

    The denominator includes each eligible donor pair with a nonzero measured
    direction in both quadrants, even if these directions oppose one another.
    Differences are first minus second in percentage points. Delete one donor
    and all incident pairs in both quadrants together. The descriptive jackknife
    requires all n deletions to leave a positive common denominator. Its SE is
    not an independent-pair SE. Conditional statistics are blank if undefined.
    """
    if shared not in _MARKERS:
        raise ValueError("Unsupported shared marker")
    _check(n, reference, decisions)
    left, right = _MARKERS[shared]
    eligible = n * (n - 1) // 2
    for first, second in combinations(_SIGNS, 2):
        r1, r2 = reference[first], reference[second]
        c1, c2 = decisions[first], decisions[second]
        # Index by 2 * established(first) + established(second).
        counts = [0] * 4
        same = 0
        same_cells = [0] * 4
        incident = [0] * n
        incident_first = [0] * n
        incident_second = [0] * n
        for k, (i, j) in enumerate(combinations(range(n), 2)):
            if r1[k] == "0" or r2[k] == "0":
                continue
            same += r1[k] == r2[k]
            state = 2 * (c1[k] != "0") + (c2[k] != "0")
            counts[state] += 1
            same_cells[state] += int(r1[k] == r2[k])
            for donor in (i, j):
                incident[donor] += 1
                incident_first[donor] += state == 2
                incident_second[donor] += state == 1
        neither, second_only, first_only, both = counts
        m = sum(counts)
        diff = first_only - second_only
        loo = [100 * (diff - incident_first[i] + incident_second[i]) /
               (m - incident[i]) for i in range(n) if m > incident[i]]
        se = ""
        if len(loo) == n:
            mean = fsum(loo) / n
            se = round(sqrt((n - 1) / n * fsum((v - mean) ** 2 for v in loo)), 6)
        yield dict(
            group=group, parent=parent, shared=shared, delta_pp=delta,
            method=method, first=first, second=second, eligible=eligible,
            measured_both=m, both=both, first_only=first_only,
            second_only=second_only, neither=neither, marker_left=left,
            marker_right=right, same_reference_direction=same,
            opposite_reference_direction=m - same,
            same_both=same_cells[3], same_first_only=same_cells[2],
            same_second_only=same_cells[1], same_neither=same_cells[0],
            opposite_both=both - same_cells[3], opposite_first_only=first_only - same_cells[2],
            opposite_second_only=second_only - same_cells[1], opposite_neither=neither - same_cells[0],
            all_both=sum(x != "0" and y != "0" for x, y in zip(c1, c2)),
            all_first_only=sum(x != "0" and y == "0" for x, y in zip(c1, c2)),
            all_second_only=sum(x == "0" and y != "0" for x, y in zip(c1, c2)),
            all_neither=sum(x == "0" and y == "0" for x, y in zip(c1, c2)),
            first_retained_pct=round(100 * (both + first_only) / m, 6) if m else "",
            second_retained_pct=round(100 * (both + second_only) / m, 6) if m else "",
            paired_difference_pp=round(100 * diff / m, 6) if m else "",
            loo_first_only_min=first_only - max(incident_first),
            loo_first_only_max=first_only - min(incident_first),
            loo_defined=len(loo),
            loo_difference_min_pp=round(min(loo), 6) if loo else "",
            loo_difference_max_pp=round(max(loo), 6) if loo else "",
            jackknife_se_pp=se,
        )
