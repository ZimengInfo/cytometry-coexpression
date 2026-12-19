"""Compare the double-positive percentages of two gated records X and Y.

Each triple N A B gives the total number of gated parent events N and the
numbers positive for markers A and B among those same events.
Supply X first and Y second.
Optionally repeat both triples, in that order, for another instrument.
Use exact counts only. Rounded percentages and separately sampled tubes are
outside this calculation. Bounds describe fixed gated records only.

Synthetic example only (two records on each of two instruments):
  python compare_counts.py 100 95 90 100 20 20 --second 80 74 70 80 24 20 --delta 5 --tables
"""
import argparse
from fractions import Fraction as F


def endpoints(n, a, b):
    """Return the two attainable quadrant tables in ++, +-, -+, -- order."""
    if any(type(v) is not int for v in (n, a, b)) or n <= 0 or not (0 <= a <= n and 0 <= b <= n):
        raise ValueError('Each N A B triple requires integers with N > 0 and 0 <= A, B <= N.')
    return tuple((q, a-q, b-q, n-a-b+q) for q in (max(0, a+b-n), min(a, b)))


def percentages(triple):
    return tuple(F(100 * t[0], triple[0]) for t in endpoints(*triple))


def gap(x, y):
    """Sharp minimum and maximum of X minus Y in percentage points."""
    lx, ux = percentages(x)
    ly, uy = percentages(y)
    return lx-uy, ux-ly


def decide(gaps, delta=0):
    """Return the common decision and sharp lower bound in the chosen direction."""
    if len(gaps) not in (1, 2) or delta < 0:
        raise ValueError('Use one or two gap intervals and a nonnegative cutoff.')
    signs = {1 if lo > delta else -1 if hi < -delta else 0 for lo, hi in gaps}
    if signs == {1}:
        return 'X higher', min(lo for lo, _ in gaps)
    if signs == {-1}:
        return 'Y higher', min(-hi for _, hi in gaps)
    return ('opposite' if signs == {-1, 1} else 'unresolved'), None


def interval(pair):
    return '[{:.6f}, {:.6f}]'.format(*map(float, pair))


def report(gaps, delta):
    for threshold in ([0, delta] if delta else [0]):
        call, minimum = decide(gaps, threshold)
        detail = '' if minimum is None else (
            f', minimum in that direction = {minimum} pp (about {float(minimum):.6f} pp)')
        print(f'  Strict gap > {threshold} pp: {call}{detail}')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('counts', nargs=6, type=int, metavar='COUNT', help='First instrument, N A B for X then N A B for Y')
    p.add_argument('--second', nargs=6, type=int, metavar='COUNT', help='Second instrument, same specimen order')
    p.add_argument('--delta', default='0', help='Strict cutoff in percentage points, e.g. 2.5 or 5/2')
    p.add_argument('--tables', action='store_true', help='Print attainable quadrant tables at each endpoint')
    args = p.parse_args(argv)
    records = [(z[:3], z[3:]) for z in (args.counts, args.second) if z]
    try:
        gaps = [gap(x, y) for x, y in records]
        delta = F(args.delta)
        decide(gaps, delta)
    except ZeroDivisionError:
        p.error('The cutoff fraction must have a nonzero denominator.')
    except ValueError as err:
        p.error(str(err))
    print('Fixed gated records only. Displayed bounds are rounded. Decisions use exact counts.')
    for i, (x, y) in enumerate(records):
        print(f'Instrument {i+1}')
        for name, v in [('X', x), ('Y', y)]:
            print(f'  {name} compatible double-positive limits (%): {interval(percentages(v))}')
            if args.tables:
                low, high = endpoints(*v)
                print(f'    (++,+-,-+,--) at minimum {low}, at maximum {high}')
        print(f'  Signed gap X minus Y (pp): {interval(gaps[i])}')
        report([gaps[i]], delta)
    if len(gaps) == 2:
        print('Across both instruments')
        report(gaps, delta)


if __name__ == '__main__':
    main()
