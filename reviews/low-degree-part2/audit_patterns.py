"""Independent exact pattern enumeration and comparison with the shipped data."""

import json
import re
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod
from pathlib import Path
from sys import argv


ROOT = Path(__file__).resolve().parents[2]
CELLS = tuple(product(range(-1, 2), repeat=2))
FREE = (0, 0, 0)
COINCIDENCES = ((1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1))


def primitive(v):
    first = next(a for a in v if a)
    divisor = gcd(*v) * (1 if first > 0 else -1)
    return tuple(a // divisor for a in v)


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def linear(cell, p):
    return p[0] + p[1] * cell[0] + p[2] * cell[1]


def squarefree(value):
    if not value:
        return 0
    for divisor in range(2, isqrt(abs(value)) + 1):
        while value % (divisor * divisor) == 0:
            value //= divisor * divisor
    return value


def arrangement():
    lines = [(1, *c) for c in CELLS]
    crossing = {primitive(cross(a, b)) for a, b in combinations(lines, 2)}
    all_lines = lines + [(0, *c) for c in COINCIDENCES]
    multiple = {primitive(cross(a, b)) for a, b in combinations(all_lines, 2)}
    assert len(crossing) == 20 and len(multiple) == 45
    assert Counter(sum(linear(c, p) == 0 for c in CELLS) for p in crossing) == {2: 12, 3: 8}
    assert all(sum(a * p[1] + b * p[2] == 0 for a, b in COINCIDENCES) == 1 for p in crossing)
    assert [sum(a * p[1] + b * p[2] == 0 for p in crossing) for a, b in COINCIDENCES] == [3] * 4 + [2] * 4
    assert {linear(c, p) for p in crossing for c in CELLS} == set(range(-2, 5))
    path = ROOT / 'search/low-degree/arrangement_classes.json'
    rows = json.loads(path.read_text())['multiple_points']
    assert {tuple(row['point']) for row in rows} == multiple
    for row in rows:
        p = row['point']
        values = {f'{i},{j}': linear((i, j), p) for i, j in CELLS}
        assert row['values'] == values, row
        assert row['classes'] == {c: squarefree(v) for c, v in values.items()}, row
    return sorted(crossing)


def crossing_by_xor(types):
    """Bucket unordered contact lists by size and exclusive-or, using pairs."""
    buckets = [defaultdict(list) for _ in range(5)]
    buckets[0][0] = [()]
    for i, (_, mask) in enumerate(types):
        buckets[1][mask].append((i,))
    for i, j in combinations_with_replacement(range(len(types)), 2):
        buckets[2][types[i][1] ^ types[j][1]].append((i, j))
    return buckets


def crossing_tuples(buckets, size, target):
    if size <= 2:
        yield from buckets[size].get(target, ())
        return
    for mask, left in buckets[2].items():
        for pair in left:
            for right in buckets[size - 2].get(mask ^ target, ()):
                if pair[-1] <= right[0]:
                    yield pair + right


def symmetry_maps(cells):
    maps = []
    for flip, s, d in product((False, True), (-1, 1), (-1, 1)):
        def action(i, j):
            return (s * j, d * i) if flip else (s * i, d * j)

        image = tuple(action(*c) for c in cells)
        if set(image) != set(cells):
            continue
        masks = tuple(sum(1 << cells.index(c) for bit, c in enumerate(image) if mask >> bit & 1)
                      for mask in range(1 << len(cells)))
        maps.append((flip, s, d, masks))
    return maps


def orbit_key(places, maps):
    return min(tuple(sorted((primitive((m, s * (y if flip else x), d * (x if flip else y)))
                             if (m, x, y) != FREE else FREE, masks[mask])
                            for (m, x, y), mask in places)) for flip, s, d, masks in maps)


def parse_places(text, cells):
    out = []
    for place in text.split('; '):
        where, odd = place.split(' odd ')
        p = FREE if where == 'free' else tuple(map(int, where.strip('()').split(':')))
        O = (tuple(map(int, c)) for c in re.findall(r'\((-?\d+),(-?\d+)\)', odd))
        out.append((p, sum(1 << cells.index(c) for c in O)))
    return out


def audit(cells, crossing, records):
    k = len(cells)
    full = (1 << k) - 1
    types = []
    evaluations = {}
    conjugate = set()
    even = [n for n in range(1 << k) if n.bit_count() % 2 == 0]
    for point in crossing:
        values = [linear(c, point) for c in cells]
        through = sum(1 << i for i, v in enumerate(values) if not v)
        for O in range(1, through + 1):
            if O & through == O:
                types.append((point, O))
                if O.bit_count() >= 2:
                    conjugate.add(O)
        evaluations[point] = [
            (n, squarefree(prod(v for i, v in enumerate(values) if n >> i & 1)))
            for n in even if n and not (n & through)
        ]
    buckets = crossing_by_xor(types)
    maps = symmetry_maps(cells)
    force_cache = {}

    def forced(places):
        masks = tuple(sorted({O for _, O in places}))
        points = tuple(sorted({p for p, _ in places if p != FREE}))
        signature = (masks, points)
        if signature in force_cache:
            return force_cache[signature]
        relations = {n for n in even if all((n & O).bit_count() % 2 == 0 for O in masks)}
        dimension = len(relations).bit_length() - 1
        values = {0: 1}
        for point in points:
            for n, value in evaluations[point]:
                if n not in relations:
                    continue
                if n in values:
                    if values[n] != value:
                        force_cache[signature] = ('inconsistent', dimension, None)
                        return force_cache[signature]
                else:
                    values.update({a ^ n: squarefree(b * value) for a, b in values.items()})
        rank = len(values).bit_length() - 1
        if any(value != 1 for value in values.values()):
            verdict = 'forced_nontrivial'
        elif rank == 0:
            verdict = 'unconstrained'
        elif rank == dimension:
            verdict = 'trivial_fully_forced'
        else:
            verdict = 'trivial_partly_forced'
        force_cache[signature] = (verdict, dimension, rank)
        return force_cache[signature]

    counts = Counter()
    orbits = {}
    unforced_orbits = set()
    multi_conjugate = Counter()
    singletons = tuple(1 << i for i in range(k))
    for f, mode in enumerate(('crossing_only', 'one_free', 'two_free')):
        free_cases = list(combinations_with_replacement(singletons, f))
        if f == 2:
            free_cases.extend((O, O) for O in sorted(conjugate))
        for free in free_cases:
            free_mask = 0
            for O in free:
                free_mask ^= O
            for B in (2, 3, 4):
                if B < f:
                    continue
                for goal in (free_mask, free_mask ^ full):
                    for ix in crossing_tuples(buckets, B - f, goal):
                        places = tuple(types[i] for i in ix) + tuple((FREE, O) for O in free)
                        counts['patterns_parity_ok'] += 1
                        verdict, dim, rank = forced(places)
                        counts[verdict] += 1
                        if free and free[0].bit_count() >= 2:
                            multi_conjugate[verdict] += 1
                        if verdict not in ('inconsistent', 'forced_nontrivial'):
                            assert any(all(a * p[1] + b * p[2] == 0 for p, _ in places if p != FREE)
                                       for a, b in COINCIDENCES[:4]), places
                            key = orbit_key(places, maps)
                            if rank:
                                orbits[key] = (B, dim, rank)
                            else:
                                unforced_orbits.add(key)
        rec = records[mode]
        assert all(counts[key] == value for key, value in rec['stats'].items()), (mode, counts, rec['stats'])
        expected = {orbit_key(parse_places(s['pattern'], cells), maps): (s['B'], s['dimN'], s['forced_rank'])
                    for s in rec['survivors']}
        assert orbits == expected and len(orbits) == len(rec['survivors']), mode
        print(mode, counts['patterns_parity_ok'], len(orbits), len(unforced_orbits), flush=True)
    print('Conjugate pairs with multi-cell masks:', dict(multi_conjugate), flush=True)


def cell_line_lifts(configurations, crossing):
    rows = json.loads((ROOT / 'search/low-degree/cell_line_lifts.json').read_text())
    saved = {(row['config'], tuple(row['cell'])): (row['B'], row['genus']) for row in rows}
    low = []
    for name, cells in configurations.items():
        for c in cells:
            B = sum(not linear(c, p) and any(d != c and not linear(d, p) for d in cells)
                    for p in crossing)
            genus = 1 + (2 ** (B - 3)) * (B - 4)
            assert (B, genus) == saved[name, c]
            if genus <= 1:
                low.append((name, c, genus))
    assert len(saved) == 80 and len(low) == 29
    print('Cell-line lifts:', len(low), 'of', len(saved), 'genus 0:', [r for r in low if r[2] == 0])


def main():
    crossing = arrangement()
    print('Arrangement: 45 points and exact class vectors agree.')
    source = json.loads((ROOT / 'surfaces/invariants/configurations.json').read_text())['configurations']
    configs = {row['name']: tuple(sorted(map(tuple, row['cells']))) for row in source if row['k'] in (7, 8)}
    cell_line_lifts(configs, crossing)
    records = json.loads((ROOT / 'search/low-degree/patterns.json').read_text())
    for name in argv[1:] or configs:
        print(name, flush=True)
        audit(configs[name], crossing, {mode: rows[name] for mode, rows in records.items()})


if __name__ == '__main__':
    main()
