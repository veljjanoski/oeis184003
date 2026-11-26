"""Fetch the column and diagonal entries and check every 'Empirical' line they carry against the formula.
z = 2: A183995-A184002 (recurrence + Colin Barker's g.f.), z = 3: A184021-A184028 (recurrence), tables' columns of
A237015 are separate entries (found through the table's cross-references)."""
import json, re, sys, time, urllib.request, urllib.parse
import sympy as sp
from formula import T

x = sp.symbols("x")


def fetch(ids):
    q = "|".join("id:A%06d" % i for i in ids)
    url = "https://oeis.org/search?" + urllib.parse.urlencode({"q": q, "fmt": "json"})
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "oeis-scan/0.1"}), timeout=60) as r:
        data = json.loads(r.read().decode("utf-8"))
    return {e["number"]: e for e in data}


def series_coeffs(num, den, count):
    pn = [int(c) for c in sp.Poly(num, x).all_coeffs()[::-1]]
    pd = [int(c) for c in sp.Poly(sp.expand(den), x).all_coeffs()[::-1]]
    assert pd[0] == 1
    out = []
    for i in range(count):
        out.append((pn[i] if i < len(pn) else 0) - sum(pd[j] * out[i - j] for j in range(1, min(i, len(pd) - 1) + 1)))
    return out


def rec_from_text(s):
    """coefficients c_1.. of a(n) = c_1 a(n-1) + ... parsed from an OEIS formula line"""
    s = s.replace(" ", "")
    rhs = s.split("a(n)=", 1)[1].rstrip(".")
    terms = re.findall(r"([+-]?\d*)\*?a\(n-(\d+)\)", rhs)
    out = {}
    for c, lag in terms:
        out[int(lag)] = int(c) if c not in ("", "+", "-") else (1 if c != "-" else -1)
    return [out.get(i, 0) for i in range(1, max(out) + 1)]


fails = 0
for z, div, first in ((2, 1, 183995), (3, 8, 184021)):
    ents = {}
    for chunk in (range(first, first + 4), range(first + 4, first + 8)):
        ents.update(fetch(chunk)); time.sleep(1.5)
    for idx in range(8):
        a = first + idx
        k = idx + 1
        e = ents[a]
        seq = [T(n + 1, k + 1, z) // div for n in range(1, 260)]
        assert all(T(n + 1, k + 1, z) % div == 0 for n in range(1, 260))
        for line in e.get("formula", []):
            if "a(n)" in line and "a(n-1)" in line:
                rec = rec_from_text(line)
                d = len(rec)
                bad = sum(seq[i] != sum(rec[j] * seq[i - 1 - j] for j in range(d)) for i in range(d, len(seq)))
                fails += bad
                print("A%d k=%d: recurrence of order %d holds for n <= 259: %s" % (a, k, d, "OK" if bad == 0 else "FAIL"), flush=True)
            if "g.f." in line.lower():
                m = re.search(r"g\.f\.:\s*(.*?)\.\s*-\s*_", line)
                expr = m.group(1).replace("^", "**")
                expr = re.sub(r"(\d)\(", r"\1*(", expr).replace(")(", ")*(")
                gf = sp.sympify(expr, locals={"x": x})
                num, den = sp.fraction(sp.together(gf))
                c0 = sp.Poly(sp.expand(den), x).all_coeffs()[-1]
                num, den = sp.expand(num / c0), sp.expand(den / c0)
                cs = series_coeffs(num, den, 201)
                ok = cs[0] == 0 and cs[1:] == seq[:200]
                fails += not ok
                print("A%d k=%d: empirical g.f. equals the formula for n = 1..200: %s" % (a, k, "OK" if ok else "FAIL"), flush=True)
print("ALL COLUMN LINES TRUE" if fails == 0 else "FAILURES: %d" % fails)
