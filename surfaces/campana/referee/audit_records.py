"""Check coverage and bookkeeping of the author's archived data without running their code.

usage:  python3 audit_records.py ../data

(The file names were adapted to the layout of this folder when it was prepared for publication: the twisted-dimension
tables are merged into data/twist_m{3,4,6}_j0_p524287.json, the Riemann-Roch rows including all eight lines are in
data/rr_check.json, the Singular verdicts in data/singular_m6.txt and the single-block systems in data/certificates/.)
"""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import json
import re
import sys

out = Path(sys.argv[1])
cells = list(product((-1, 0, 1), repeat=2))
lines = [frozenset(c for c in cells if c[0] == t) for t in (-1, 0, 1)]
lines += [frozenset(c for c in cells if c[1] == t) for t in (-1, 0, 1)]
lines += [frozenset(c for c in cells if c[0] == t*c[1]) for t in (1, -1)]

def images(s):
    orbit = set()
    for swap, a, b in product((False, True), (-1, 1), (-1, 1)):
        line_indices = []
        for i in s:
            transformed = frozenset((a*y,b*x) if swap else (a*x,b*y) for x,y in lines[i])
            line_indices.append(lines.index(transformed))
        orbit.add(tuple(sorted(line_indices)))
    return orbit

characters = {s for count in (2,4,6,8) for s in combinations(range(8),count)}
reps = {min(images(s)) for s in characters}
assert len(reps) == 33 and len(characters) == 127

for degree in (3,4,6):
    files = [out/f"twist_m{degree}_j0_p524287.json"]
    rows = {}
    for file in files:
        for record in json.loads(file.read_text()):
            s = tuple(record["S"])
            assert s not in rows
            rows[s] = record["dim"]
            assert record["orbit_size"] in (None, len(images(s)))
    assert set(rows) == reps
    positive = sum(len(images(s)) for s,d in rows.items() if d)
    total = sum(len(images(s))*d for s,d in rows.items())
    print(degree, "orbits", len(rows), "positive characters", positive, "sum of twisted dimensions",total)
    if degree==6:
        active = {t for s,d in rows.items() if d for t in images(s)}

rr = json.loads((out/"rr_check.json").read_text())
for row in rr:
    # untwisted chi at (m,J)=(1,6) is 2016, node correction is +16|S|
    assert row["dim"] == 2016 + 16*len(row["S"])
print("RR rows", [r["S"] for r in rr])

pair_rows = json.loads((out/"pair_m6.json").read_text())
assert len(pair_rows)==8
for row in pair_rows:
    print("index two", row["S"], "cross B deficiency count",len(row["stepB_cross_deficient"]))
closed = images((0,1)) | images((1,6))
interrupted = images((0,4)) | images((0,6))
assert closed <= active and interrupted <= active
print("closed from zero twist",len(characters-active),"closed with active twist",len(closed),
      "mixed GB interrupted",len(interrupted),"mixed GB unattempted",len(active-closed-interrupted))

log = (out/"singular_m6.txt").read_text()
assert len(re.findall(r"\bdim 0\b",log)) == 58
for rep in ((0,1),(1,6)):
    f = out/"certificates"/("pairsupp_m6_S"+"-".join(map(str,rep))+"_block1.sing")
    src = f.read_text()
    n = int(re.search(r"x\(1\.\.(\d+)\)",src)[1])
    equations = src.split("ideal I =",1)[1].split(";",1)[0].split(",")
    squares = set()
    for eq in equations:
        term = re.fullmatch(r"\s*\d+\*x\((\d+)\)\*x\(\1\)\s*",eq)
        if term:
            squares.add(int(term[1]))
    missing = set(range(1,n+1))-squares
    relevant = [eq.strip() for eq in equations if any(f"x({i})*x({i})" in eq for i in missing)]
    print("single block",rep,"vars",n,"quadrics",len(equations),"standalone squares missing",sorted(missing))
    if n==20:
        print("additional equations containing missing squares",relevant)
