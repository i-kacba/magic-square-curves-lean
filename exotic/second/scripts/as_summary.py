"""Summary of the line-preimage test on the nine-square surface (PART2.md, section 1.4).

Reads exotic/second/data/as_lines_all.jsonl (seed 1, all 126 projections) and
exotic/second/data/as_lines_seed2.jsonl (seed 2, the nine projections where the seed-1 chart missed
lines), written by
    sage exotic/second/scripts/as_lines_batch.sage 0 1 exotic/second/data/as_lines_all.jsonl
    sage exotic/second/scripts/as_lines_batch.sage 0 1 exotic/second/data/as_lines_seed2.jsonl 2 15,17,24,54,58,62,102,123,124
(one JSON line per Galois orbit of lines on one of the 126 quartic del Pezzo projections). For each
projection it uses a run whose number of lines equals the expected number (16 for a smooth quartic del
Pezzo, 8 with one collinear triple among the five cells (two nodes), 4 with two (four nodes); Auel-Singer,
Table 1) and reports:
genus distribution, self-intersection of a smooth component (K_V = O(3)), and every prime >= 5 that is
ramified in the field of a line or at which a relation constant has odd valuation (which would make the
component field ramified there). Theorem F'' predicts none for negative components.

Run from the repository root: .venv/bin/python exotic/second/scripts/as_summary.py
Output: exotic/second/data/as_lines_summary.json
"""
import collections
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
import itertools
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def det3(a, b, c):
    m = [(1,) + a, (1,) + b, (1,) + c]
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


EXPECTED = {0: 16, 1: 8, 2: 4}
runs = []
for name in ('as_lines_all.jsonl', 'as_lines_seed2.jsonl'):
    path = os.path.join(ROOT, 'exotic', 'second', 'data', name)
    by = collections.defaultdict(list)
    for line in open(path):
        r = json.loads(line)
        by[tuple(map(tuple, r['five_set']))].append(r)
    runs.append(by)
recs, complete = [], 0
for fs in sorted(runs[0]):
    t = sum(1 for x in itertools.combinations(fs, 3) if det3(*x) == 0)
    chosen = None
    for by in runs:
        rs = by.get(fs, [])
        if sum(r['orbit_size'] for r in rs) == EXPECTED[t]:
            chosen = rs
            break
    if chosen is None:
        chosen = runs[0][fs]
    else:
        complete += 1
    recs += chosen
skipped = [r for r in recs if 'skipped' in r]
lines = [r for r in recs if 'skipped' not in r]
five_sets = {tuple(map(tuple, r['five_set'])) for r in recs}
genus = collections.Counter()
for r in lines:
    genus[(r['genus'], r['component_degree'], r['Y2_if_smooth'])] += r['orbit_size']
bad = [r for r in lines if any(p >= 5 for p in r['primes_ramified_in_line_field'])
       or any(p >= 5 for p in r['odd_primes_with_odd_kappa_valuation'])]
primes = sorted({p for r in lines for p in r['primes_ramified_in_line_field'] + r['odd_primes_with_odd_kappa_valuation']})
out = {'five_sets_processed': len(five_sets), 'five_sets_with_complete_line_count': complete, 'five_sets_skipped': len({tuple(map(tuple, r['five_set'])) for r in skipped}),
       'line_orbits': len(lines), 'lines': sum(r['orbit_size'] for r in lines),
       'genus_degree_square_distribution': {f'g={g}, deg={d}, Y2_if_smooth={y}': n for (g, d, y), n in sorted(genus.items())},
       'primes_involved': primes, 'records_with_a_prime_at_least_5': bad}
print(json.dumps({k: v for k, v in out.items() if k != 'records_with_a_prime_at_least_5'}, indent=1))
print('records with a prime >= 5:', len(bad))
for r in bad[:10]:
    print(r)
json.dump(out, open(os.path.join(ROOT, 'exotic', 'second', 'data', 'as_lines_summary.json'), 'w'), indent=1)
