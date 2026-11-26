"""Closed formula for the number of m x l arrays over 0..z with all 2 x 2 block sums equal (m, l >= 2).

    T_z(m, l) = sum over a, b, c, d in 0..z of
                F(ceil(m/2), a) * F(ceil(l/2), b) * F(floor(m/2), c) * F(floor(l/2), d)
                * w(a, b) * w(b, c) * w(c, d) * w(d, a)

    w(i, j)  = max(0, z + 1 - i - j)
    F(g, 0)  = 1
    F(g, r)  = (r+1)^g - 2 r^g + (r-1)^g   for r >= 1
               (= number of vectors in {0..r}^g with minimum 0 and maximum r)

a, c are the spreads (max - min) of the even-row and odd-row parameters, b, d those of the even and odd columns.
Exact integer arithmetic only.
"""


def F(g, r):
    if r == 0:
        return 1
    return (r + 1) ** g - 2 * r ** g + (r - 1) ** g


def T(m, l, z):
    assert m >= 2 and l >= 2
    mE, mO, lE, lO = (m + 1) // 2, m // 2, (l + 1) // 2, l // 2
    w = lambda i, j: max(0, z + 1 - i - j)
    fa = [F(mE, r) for r in range(z + 1)]
    fb = [F(lE, r) for r in range(z + 1)]
    fc = [F(mO, r) for r in range(z + 1)]
    fd = [F(lO, r) for r in range(z + 1)]
    total = 0
    for a in range(z + 1):
        for b in range(z + 1 - a):
            wab = w(a, b)
            for c in range(z + 1 - b):
                wbc = w(b, c)
                for d in range(z + 1 - max(a, c)):
                    total += fa[a] * fb[b] * fc[c] * fd[d] * wab * wbc * w(c, d) * w(d, a)
    return total


if __name__ == "__main__":
    print("z=2 table, rows n=1..4, k=1..6:")
    for n in range(1, 5):
        print("  ", [T(n + 1, k + 1, 2) for k in range(1, 7)])
