"""Consequences of the closed formula, checked exactly with sympy:

  A. the expanded form of T for z = 2 (and z = 3) in the symbols
       P2 = 2^ceil(m/2), P3 = 3^ceil(m/2), ...   Q2 = 2^floor(m/2), ...   (m = n+1 rows)
       R2 = 2^ceil(l/2), ...                     S2 = 2^floor(l/2), ...   (l = k+1 columns)
  B. the characteristic polynomial that annihilates every row and column, against the "Empirical" recurrences
     printed in A184003 (order 9) and A184029 (order 15),
  C. Colin Barker's empirical generating functions in A183995 .. A184002 against the formula (first 60 terms;
     a rational function with the proved denominator is fixed by its first 9 coefficients).
"""
import sympy as sp
from formula import T

x = sp.symbols("x")


def expanded(z):
    """T_z as a polynomial in symbols p_r = r^ceil(m/2), q_r = r^floor(m/2), u_r = r^ceil(l/2), v_r = r^floor(l/2)."""
    def sym(name):
        return {r: (sp.Integer(1) if r == 1 else sp.Symbol("%s%d" % (name, r))) for r in range(0, z + 2)}
    P, Q, U, V = sym("P"), sym("Q"), sym("R"), sym("S")
    for d in (P, Q, U, V):
        d[0] = sp.Integer(0)

    def F(s, r):
        return sp.Integer(1) if r == 0 else s[r + 1] - 2 * s[r] + s[r - 1]

    w = lambda i, j: max(0, z + 1 - i - j)
    tot = 0
    for a in range(z + 1):
        for b in range(z + 1):
            for c in range(z + 1):
                for d in range(z + 1):
                    k = w(a, b) * w(b, c) * w(c, d) * w(d, a)
                    if k:
                        tot += k * F(P, a) * F(U, b) * F(Q, c) * F(V, d)
    return sp.expand(tot), (P, Q, U, V)


def eval_expanded(expr, syms, m, l, z):
    P, Q, U, V = syms
    sub = {}
    for r in range(2, z + 2):
        sub[P[r]] = r ** ((m + 1) // 2)
        sub[Q[r]] = r ** (m // 2)
        sub[U[r]] = r ** ((l + 1) // 2)
        sub[V[r]] = r ** (l // 2)
    return int(expr.subs(sub))


print("A. expanded forms")
for z in (1, 2, 3):
    e, syms = expanded(z)
    bad = sum(eval_expanded(e, syms, m, l, z) != T(m, l, z) for m in range(2, 12) for l in range(2, 12))
    print("  z = %d: %d monomials, check against formula.T on 100 sizes: %s" % (z, len(e.as_ordered_terms()), "OK" if bad == 0 else "FAIL"))
    if z <= 2:
        print("   ", e)
        # grouped by the row symbols, for the write-up
        P, Q, U, V = syms
        col = sp.collect(e, [P[r] for r in range(2, z + 2)] + [Q[r] for r in range(2, z + 2)], evaluate=False)
        for mon in sorted(col, key=lambda t: sp.default_sort_key(t)):
            print("      [%s] * (%s)" % (mon, sp.factor(col[mon])))

print("B. recurrences")


def charpoly(z):
    """lcm of (x - r) for r = 1..z+1 and (x^2 - r s) for 1 <= r < s <= z+1."""
    p = sp.Integer(1)
    for r in range(1, z + 2):
        p = sp.lcm(p, x - r)
    for r in range(1, z + 2):
        for s in range(r + 1, z + 2):
            p = sp.lcm(p, x ** 2 - r * s)
    return sp.Poly(sp.expand(p), x)


emp9 = [6, 0, -60, 85, 150, -360, 0, 396, -216]
emp15 = [8, 16, -268, 189, 3388, -5824, -20048, 49756, 52752, -196896, -24192, 369216, -131328, -262656, 165888]
for z, emp, name in ((2, emp9, "A184003"), (3, emp15, "A184029")):
    cp = charpoly(z)
    coeffs = cp.all_coeffs()            # x^d + c1 x^(d-1) + ...   ->  a(n) = -c1 a(n-1) - ...
    rec = [-c for c in coeffs[1:]]
    print("  z = %d: degree %d, recurrence %s" % (z, cp.degree(), rec))
    print("        equals the empirical recurrence of %s: %s" % (name, rec == emp))
    # and the recurrence really holds for the formula, rows and columns, far beyond the b-files
    d = cp.degree()
    bad = 0
    for l in range(2, 14):
        seq = [T(m, l, z) for m in range(2, 2 + d + 40)]
        for i in range(d, len(seq)):
            bad += seq[i] != sum(rec[j] * seq[i - 1 - j] for j in range(d))
    print("        holds for the formula in columns k = 1..12, 40 steps each: %s" % ("OK" if bad == 0 else "FAIL"))

print("C. Barker's empirical generating functions (z = 2 columns)")
den = (1 - x) * (1 - 2 * x) * (1 - 3 * x) * (1 - 2 * x ** 2) * (1 - 3 * x ** 2) * (1 - 6 * x ** 2)
barker = {
    183995: x * (81 - 315 * x - 665 * x ** 2 + 3549 * x ** 3 + 270 * x ** 4 - 12000 * x ** 5 + 6300 * x ** 6 + 12420 * x ** 7 - 9720 * x ** 8),
    183996: 3 * x * (57 - 239 * x - 425 * x ** 2 + 2673 * x ** 3 - 234 * x ** 4 - 8968 * x ** 5 + 5676 * x ** 6 + 9252 * x ** 7 - 7992 * x ** 8),
    184002: 3 * x * (11845 - 57723 * x - 64405 * x ** 2 + 637013 * x ** 3 - 299778 * x ** 4 - 2096536 * x ** 5 + 1958172 * x ** 6 + 2114964 * x ** 7 - 2396952 * x ** 8),
}
def series_coeffs(num, den, count):
    """First `count` power-series coefficients of num/den (integer polynomials in x, den(0) = 1)."""
    pn = sp.Poly(num, x).all_coeffs()[::-1]
    pd = sp.Poly(sp.expand(den), x).all_coeffs()[::-1]
    assert pd[0] == 1
    out = []
    for i in range(count):
        c = (pn[i] if i < len(pn) else 0) - sum(pd[j] * out[i - j] for j in range(1, min(i, len(pd) - 1) + 1))
        out.append(int(c))
    return out


for a, num in barker.items():
    k = a - 183994
    cs = series_coeffs(num, den, 201)
    ok = cs[0] == 0 and cs[1:] == [T(n + 1, k + 1, 2) for n in range(1, 201)]
    print("  A%d (k = %d): g.f. agrees with the formula for n = 1..200: %s" % (a, k, ok), flush=True)
    # numerator predicted by the formula: (series of the formula) * den, terms up to x^9
    dc = sp.Poly(sp.expand(den), x).all_coeffs()[::-1]
    fs = [0] + [T(n + 1, k + 1, 2) for n in range(1, 12)]
    pred = [sum(int(dc[j]) * fs[i - j] for j in range(0, min(i, len(dc) - 1) + 1)) for i in range(0, 12)]
    bn = [int(c) for c in sp.Poly(num, x).all_coeffs()[::-1]]
    bn = bn + [0] * (12 - len(bn))
    print("        numerator derived from the formula equals Barker's (and vanishes above x^9): %s" % (pred == bn), flush=True)
