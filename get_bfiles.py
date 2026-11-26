"""Download the OEIS b-files used by check_all.py into ./bfiles (they are OEIS data and are not kept in this repo).

Tables:    A184003 (z = 2), A237015 (z = 3), A184029 (z = 3, divided by 8), A183986 (z = 1, divided by 4)
Columns:   A183995-A184002 (z = 2), A184021-A184028 (z = 3, divided by 8)
Diagonals: A183994 (z = 2), A184020 (z = 3, divided by 8)
"""
import os, time, urllib.request

IDS = [183986, 184003, 184029, 237015, 183994, 184020] + list(range(183995, 184003)) + list(range(184021, 184029))
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, "bfiles"), exist_ok=True)
for a in IDS:
    path = os.path.join(here, "bfiles", "b%d.txt" % a)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        continue
    url = "https://oeis.org/A%06d/b%06d.txt" % (a, a)
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "oeis-check/0.1"}), timeout=60) as r:
        data = r.read()
    with open(path, "wb") as f:
        f.write(data)
    print("A%06d: %d bytes" % (a, len(data)))
    time.sleep(1)
print("done")
