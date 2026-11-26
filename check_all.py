"""Checks of the closed formula (formula.T) against
  1. the definition (brute.count_def) on every size small enough for full enumeration,
  2. the independent row-by-row count (brute.count_rows) on larger sizes, z = 1..6,
  3. every term of the OEIS b-files of the three tables and of their column / diagonal sequences,
  4. Howroyd's closed formula for the binary table A183986.
Prints one line per check and a final verdict. Exact integers only.
"""
import os
from brute import count_def, count_rows
from formula import T

HERE = os.path.dirname(os.path.abspath(__file__))


def bfile(a):
    out = []
    for line in open(os.path.join(HERE, "bfiles", "b%d.txt" % a), encoding="utf-8"):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        i, v = line.split()[:2]
        out.append((int(i), int(v)))
    assert [i for i, _ in out] == list(range(1, len(out) + 1)), "b-file index gap in A%d" % a
    return [v for _, v in out]


def antidiagonal_pairs(count):
    """(n, k) for the first `count` terms of a table read by antidiagonals, n, k >= 1."""
    out = []
    t = 1
    while len(out) < count:
        for n in range(1, t + 1):
            out.append((n, t + 1 - n))
            if len(out) == count:
                break
        t += 1
    return out


fails = 0


def report(name, n, bad):
    global fails
    fails += bad
    print("%-58s %5d terms  %s" % (name, n, "OK" if bad == 0 else "FAIL (%d)" % bad))


# 1. definition
n = bad = 0
for z in (1, 2, 3, 4, 5):
    for m in range(2, 9):
        for l in range(2, 9):
            if (z + 1) ** (m * l) > 6_000_000:
                continue
            n += 1
            bad += count_def(m, l, z) != T(m, l, z)
report("formula vs definition (full enumeration)", n, bad)

# 2. row-by-row count
n = bad = 0
limits = {1: 13, 2: 9, 3: 7, 4: 6, 5: 5, 6: 5}
for z, top in limits.items():
    for m in range(2, 14):
        for l in range(2, top + 1):
            n += 1
            bad += count_rows(m, l, z) != T(m, l, z)
            # the count must not depend on which side is called rows
            bad += T(m, l, z) != T(l, m, z)
report("formula vs row-by-row count, z = 1..6", n, bad)

# 3. b-files
tables = [(184003, 2, 1), (237015, 3, 1), (184029, 3, 8), (183986, 1, 4)]
for a, z, div in tables:
    vals = bfile(a)
    pairs = antidiagonal_pairs(len(vals))
    bad = 0
    for (nn, kk), v in zip(pairs, vals):
        t = T(nn + 1, kk + 1, z)
        bad += (t % div != 0) or (t // div != v)
    report("A%d table (z = %d, divided by %d)" % (a, z, div), len(vals), bad)

columns = [(183995 + i, 2, 1, i + 1) for i in range(8)] + [(184021 + i, 3, 8, i + 1) for i in range(8)]
for a, z, div, k in columns:
    vals = bfile(a)
    bad = 0
    for nn, v in enumerate(vals, start=1):
        t = T(nn + 1, k + 1, z)
        bad += (t % div != 0) or (t // div != v)
    report("A%d column k = %d (z = %d, divided by %d)" % (a, k, z, div), len(vals), bad)

for a, z, div in [(183994, 2, 1), (184020, 3, 8)]:
    vals = bfile(a)
    bad = 0
    for nn, v in enumerate(vals, start=1):
        t = T(nn + 1, nn + 1, z)
        bad += (t % div != 0) or (t // div != v)
    report("A%d diagonal (z = %d, divided by %d)" % (a, z, div), len(vals), bad)

# 4. Howroyd's formula for the binary table (A183986, Mar 09 2024)
n = bad = 0
for nn in range(1, 40):
    for kk in range(1, 40):
        h = -2 + 2 ** (nn - 1) + 2 ** (kk - 1) + 2 ** ((nn - 1) // 2) + 2 ** (nn // 2) + 2 ** ((kk - 1) // 2) + 2 ** (kk // 2)
        n += 1
        bad += 4 * h != T(nn + 1, kk + 1, 1)
report("z = 1 formula vs Howroyd's formula in A183986", n, bad)

print("ALL CHECKS PASS" if fails == 0 else "SOME CHECK FAILED: %d" % fails)
