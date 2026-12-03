"""Galois-null pieces per configuration (PART2.md, section 2, Proposition G).

From data/ns_field.json (run ns_field.py first): for each seven-cell configuration A and each even
T of A, the dimension of NS_T and of its Galois-invariant part. A piece is "Galois-null" when NS_T != 0
but (NS_T)^Gal = 0. For a curve Y over Q with trivial obstruction (the prize situation) the class
component e_T[Y] vanishes on every Galois-null piece (Proposition G), i.e. the two sheets of its plane
image in W_T are numerically equivalent.

Run from the repository root: .venv/bin/python exotic/second/scripts/galois_null.py
Output: exotic/second/data/galois_null.json
"""
import json
import os
from collections import defaultdict

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
ns = json.load(open(os.path.join(ROOT, 'exotic', 'second', 'data', 'ns_field.json')))['configurations']
out = {}
for name, rec in sorted(ns.items()):
    dim, inv = defaultdict(int), defaultdict(int)
    for kind, T, ch in rec['pieces']:
        key = tuple(T)
        dim[key] += 1
        inv[key] += (ch == 1)
    by_size = defaultdict(lambda: {'pieces': 0, 'galois_null': 0, 'with_invariant': 0})
    for key in dim:
        s = by_size[len(key)]
        s['pieces'] += 1
        if inv[key] == 0:
            s['galois_null'] += 1
        else:
            s['with_invariant'] += 1
    out[name] = {str(k): v for k, v in sorted(by_size.items())}
    print(name, {k: v for k, v in sorted(by_size.items())})
json.dump(out, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'galois_null.json'), 'w'), indent=1)
