"""Reproduce Figure 1 and construct an integer completion from Section S1.

The two tables below are artificial. No study records or third-party packages
are used. Run with python code/worked_example.py from the software directory.
"""
from collections import Counter
from core import interval

X = (100, 50, 49, 48, 1, 14, 18)
Y = (100, 50, 50, 48, 2, 13, 7)


def least_disagreement(table, q):
    """Corollary 1. Only counts inside the marginal interval are possible."""
    _, b, d, *_ = table
    low, high = interval(*table)
    if not (isinstance(q, int) and low <= q <= high):
        raise ValueError("The proposed count violates the marginal limits.")
    left, right = interval(*table, k=0)
    return abs(b - d) + 2 * max(left - q, 0, q - right)


def completion(table, q):
    """Make one whole-event table at the minimum disagreement, in A,B,D,C order."""
    n, b, d, x, y, u, v = table
    a, c = x + y, u + v
    h = least_disagreement(table, q)
    k = (h - abs(b - d)) // 2
    p = max(0, a + d - n, x + min(0, d - b) - k)
    p_q = max(0, a + d - n, q - v, a + d + v - n - q)
    r = max(p, p_q)
    # m is the part of the A,D overlap inside C. Allocate the rest outside C.
    m = max(0, q - v, r - min(a - q, d - u))
    universe = set(range(n))
    A = set(range(a))
    C = set(range(q)) | set(range(a, a + c - q))

    def take(events, amount):
        if not 0 <= amount <= len(events):
            raise ValueError("Infeasible allocation.")
        return set(sorted(events)[:amount])

    D = (take(A & C, m) | take(C - A, u - m) | take(A - C, r - m)
         | take(universe - (A | C), d - u - r + m))

    def nested_choice(events, size):
        # First use events in D. This nests the two choices within each stratum.
        inside = events & D
        return take(inside, min(size, len(inside))) | take(events - D, max(0, size - len(inside)))

    B = nested_choice(A, x) | nested_choice(universe - A, b - x)
    assert (n, len(B), len(D), len(A & B), len(A - B), len(C & D), len(C - D)) == table
    assert len(A & C) == q and len(B ^ D) == h
    return Counter(tuple(int(i in s) for s in (A, B, D, C)) for i in universe)


def example_differences(k):
    # Each synthetic record has 100 events. One count is one percentage point.
    lx, ux = interval(*X, k=k)
    ly, uy = interval(*Y, k=k)
    s = sum(X[-2:]) - sum(Y[-2:])
    positive = lx - uy, ux - ly
    negative = s - positive[1], s - positive[0]
    print(f"k = {k}, X minus Y in percentage points")
    for label, (left, right) in [("CD28+ CD57+", positive), ("CD28- CD57+", negative)]:
        order = "X > Y" if left > 5 else "Y > X" if right < -5 else "unresolved"
        print(f"  {label}  [{left}, {right}]  at a strict 5 pp cutoff: {order}")


if __name__ == "__main__":
    for name, table in [("X", X), ("Y", Y)]:
        print(name, "marginal limits", interval(*table), "nested limits", interval(*table, k=0))
    example_differences(0)
    example_differences(1)
    print("For X and Q = 19, least disagreement =", least_disagreement(X, 19))
    print("One possible completion. Each line gives (A,B,D,C) and a nonzero count.")
    for states, count in sorted(completion(X, 19).items()):
        print(states, count)
