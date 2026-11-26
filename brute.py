"""Counters for: m x l arrays with entries 0..z in which all 2 x 2 blocks have the same sum.

Two methods that share nothing with the closed formula in formula.py:

  count_def(m, l, z)   the definition itself: enumerate every array, test every block.
  count_rows(m, l, z)  row by row: two neighbouring rows r, r' fit for the common sum S exactly when
                       (r[j] + r[j+1]) + (r'[j] + r'[j+1]) = S for every j.

OEIS: T(n,k) of A184003 is count(n+1, k+1, 2); A237015 is z = 3; A184029 is z = 3 divided by 8;
A183986 is z = 1 divided by 4.
"""
from itertools import product
from collections import defaultdict


def count_def(m, l, z):
    """Number of m x l arrays over 0..z with all 2 x 2 block sums equal. Needs m, l >= 2."""
    assert m >= 2 and l >= 2
    total = 0
    for flat in product(range(z + 1), repeat=m * l):
        s0 = flat[0] + flat[1] + flat[l] + flat[l + 1]
        ok = True
        for i in range(m - 1):
            base = i * l
            for j in range(l - 1):
                if flat[base + j] + flat[base + j + 1] + flat[base + l + j] + flat[base + l + j + 1] != s0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            total += 1
    return total


def count_rows(m, l, z):
    """Same number, by a row-by-row count for each common block sum S."""
    assert m >= 2 and l >= 2
    # how many rows have a given profile of neighbour sums (r[0]+r[1], r[1]+r[2], ...)
    prof = defaultdict(int)
    for r in product(range(z + 1), repeat=l):
        prof[tuple(r[j] + r[j + 1] for j in range(l - 1))] += 1
    total = 0
    for S in range(0, 4 * z + 1):
        # a column of the count: ways[p] = number of ways to fill the rows so far, last row has profile p
        ways = dict(prof)
        for _ in range(m - 1):
            nxt = defaultdict(int)
            for p, w in ways.items():
                q = tuple(S - v for v in p)
                c = prof.get(q)
                if c:
                    nxt[q] += w * c
            ways = nxt
            if not ways:
                break
        total += sum(ways.values())
    return total


if __name__ == "__main__":
    # the two methods against each other on every size small enough for full enumeration
    bad = 0
    n = 0
    for z in (1, 2, 3, 4):
        for m in range(2, 8):
            for l in range(2, 8):
                if (z + 1) ** (m * l) > 6_000_000:
                    continue
                a, b = count_def(m, l, z), count_rows(m, l, z)
                n += 1
                if a != b:
                    bad += 1
                    print("MISMATCH", z, m, l, a, b)
    print("definition vs row count: %d sizes compared, %d mismatches" % (n, bad))
    print("A184003 first rows from the definition:", [count_def(2, l, 2) for l in range(2, 6)],
          [count_def(3, l, 2) for l in range(2, 5)])
