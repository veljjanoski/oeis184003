"""Are the recurrences PRINTED in the entries identical to P_2 / P_3 (not only true)?  Also the columns of A237015."""
import json, re, time, urllib.request, urllib.parse
from formula import T

EMP9 = [6, 0, -60, 85, 150, -360, 0, 396, -216]
EMP15 = [8, 16, -268, 189, 3388, -5824, -20048, 49756, 52752, -196896, -24192, 369216, -131328, -262656, 165888]


def fetch(ids):
    q = "|".join("id:A%06d" % i for i in ids)
    url = "https://oeis.org/search?" + urllib.parse.urlencode({"q": q, "fmt": "json"})
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "oeis-scan/0.1"}), timeout=60) as r:
        return {e["number"]: e for e in json.loads(r.read().decode("utf-8"))}


def rec_from_text(s):
    s = s.replace(" ", "")
    rhs = s.split("a(n)=", 1)[1]
    out = {}
    for c, lag in re.findall(r"([+-]?\d*)\*?a\(n-(\d+)\)", rhs):
        out[int(lag)] = int(c) if c not in ("", "+", "-") else (1 if c != "-" else -1)
    return [out.get(i, 0) for i in range(1, max(out) + 1)]


ids = [184003, 184029, 237015] + list(range(183994, 184003)) + list(range(184020, 184029))
ents = {}
for i in range(0, len(ids), 5):
    ents.update(fetch(ids[i:i + 5])); time.sleep(1.5)
t237 = ents[237015]
print("A237015 xref:", t237.get("xref"))
print("A237015 formula:", t237.get("formula"))
for a in sorted(ents):
    e = ents[a]
    recs = [rec_from_text(l) for l in e.get("formula", []) if "a(n)" in l and "a(n-1)" in l]
    tag = [("= P_2" if r == EMP9 else "= P_3" if r == EMP15 else "OTHER order %d" % len(r)) for r in recs]
    print("A%d %-70s recurrences printed: %s" % (a, e["name"][:70], tag if tag else "none"))
