"""Translate this folder's configuration names into the canonical names of
surfaces/invariants/configurations.json (6a..6p, 7a..7h).

  A1..A8   : seven-cell sets as numbered by catalogue.py
  I..XVI   : Bremner's labels of the six-cell sets (Acta Arith. 99 (2001), p. 290)

Run from the repository root or this folder:  python names.py
"""
import json
import os
from itertools import combinations

from arrangement import CELLS, FULL, bits, canon_set
from catalogue import BREMNER_LABELS, LAYOUT_POS

HERE = os.path.dirname(os.path.abspath(__file__))
CONF = os.path.join(HERE, '..', 'invariants', 'configurations.json')


def mask_of(cells):
    return sum(1 << CELLS.index(tuple(c)) for c in cells)


def canonical_names():
    data = json.load(open(CONF))
    out = {}
    for conf in data['configurations']:
        for orb in conf['orbit']:
            out[mask_of(orb)] = conf['name']
    return out


def table():
    canon = canonical_names()
    reps7 = {}
    for comb in combinations(range(9), 7):
        A = sum(1 << c for c in comb)
        reps7.setdefault(canon_set(A), A)
    reps7 = sorted(reps7.values(), key=canon_set)
    sevens = {f"A{k + 1}": canon[A] for k, A in enumerate(reps7)}
    sixes = {}
    for lab, pos in BREMNER_LABELS.items():
        B = FULL ^ sum(1 << LAYOUT_POS[p] for p in pos)
        sixes[lab] = canon[B]
    return sevens, sixes


if __name__ == '__main__':
    sevens, sixes = table()
    print('| this folder | canonical |')
    print('|---|---|')
    for k, v in sevens.items():
        print(f'| {k} | `{v}` |')
    print()
    print('| Bremner | canonical |')
    print('|---|---|')
    for k, v in sixes.items():
        print(f'| {k} | `{v}` |')
