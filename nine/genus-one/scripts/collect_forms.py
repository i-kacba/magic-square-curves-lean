"""Collect the kill inequalities from the order-vector files (PART2.md, section 5).

usage:  python3 collect_forms.py     (reads ../data/polevec_m*_n*.json, writes ../data/kill_forms.json)

A section with twist n*h (j = -n) and orders o_P along the exceptional curves gives, for curves of
genus <= 1 that are not integral curves of its web, the inequality  sum_P p_P m_P >= j d,  p = -o.
In the symmetric relaxation of kill_table.py only the sums (pA, pB, pO) of p over the triple
points of each type matter.  Kept: j >= 1, or j = 0 with a negative entry; for equal j only the
componentwise minimal triples.
"""
import glob
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
steps = {}
for path in sorted(glob.glob(os.path.join(HERE, "..", "data", "polevec_m*_n*.json"))):
    m, n = map(int, re.search(r"polevec_m(\d+)_n(-?\d+)", path).groups())
    j = -n
    label = "degree %d, twist %s" % (m, "0" if n == 0 else "%dh" % n)
    for rec in json.load(open(path)):
        for v in rec["vectors"]:
            t = (v["pA"], v["pB"], v["pO"])
            if j >= 1 or (j == 0 and min(t) < 0):
                steps.setdefault((j, m, label), set()).add(t)
out = [{"name": "tau (m=4, twist -h)", "step": "tau", "j": 1, "pA": 2, "pB": 2, "pO": 8}]
for (j, m, label), triples in sorted(steps.items(), key=lambda kv: (kv[0][1], kv[0][0])):
    minimal = [t for t in triples if not any(s != t and all(x <= y for x, y in zip(s, t)) for s in triples)]
    for t in sorted(minimal):
        out.append({"name": "%s: p = %s" % (label, t), "step": label, "j": j, "pA": t[0], "pB": t[1], "pO": t[2]})
json.dump(out, open(os.path.join(HERE, "..", "data", "kill_forms.json"), "w"), indent=0)
for o in out:
    print(o["name"], " j =", o["j"])
