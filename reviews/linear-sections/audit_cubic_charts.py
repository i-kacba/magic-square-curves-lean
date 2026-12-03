"""Check the exact twisted-cubic certificate coverage in both homogeneous charts."""
import argparse
from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path

import sympy as sp

from audit_charts import GRID, LS, configs, cross, dot, form

a, x = sp.symbols('a x')
F = a**4+1
SQ2 = a-a**3
ROOTS = ((-1+SQ2, -1-SQ2), (a**2, -a**2), (1+SQ2, 1-SQ2))
QUADRATICS = (x*x+2*x-1, x*x+1, -x*x+2*x+1)


def nf(z):
    return sp.rem(z.expand(), F, a)


def choice(record):
    def convert(source):
        return nf(sp.sympify(source, locals={'a': a}))

    return (record['chart'], convert(record['h_prime_root']), *map(convert, record['s_order']))


def galois_orbit(choice):
    chart, *roots = choice
    return frozenset((chart, *(nf(r.subs(a, a**j)) for r in roots)) for j in (1, 3, 5, 7))


def read(paths):
    by_config = defaultdict(list)
    for path in paths:
        for entry in json.loads(path.read_text()):
            assert entry['dim'] == -1, entry
            if 'raw' in entry:
                assert entry['raw'].strip() == '-1', entry
            by_config[entry['config']].append(entry)
    return by_config


def check_unsaturated_7a(cells):
    t, u = sp.symbols('t u')
    p = tuple(u*u*f.subs(x, t/u) for f in QUADRATICS)
    h = t - ROOTS[0][0]*u
    q = {c: (h*p[c[0]+1]).expand() for c in cells}
    for c, polynomial in q.items():
        assert nf(polynomial.subs(t, ROOTS[0][0]*u)) == 0
        assert nf(polynomial**2 - h*h*(p[1]**2+c[0]*(p[2]**2-p[0]**2)/2)) == 0
    print('7a unsaturated witness: conic over D=0 times the common linear factor h')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exact_files', type=Path, nargs='*')
    args = parser.parse_args()
    for roots, polynomial in zip(ROOTS, QUADRATICS):
        assert nf(roots[0]-roots[1]) != 0
        assert all(nf(polynomial.subs(x, r)) == 0 for r in roots)
    exact = read(args.exact_files or sorted(LS.glob('twisted_cubics_galois_*.json')))
    modular = read([LS / 'twisted_cubics_modp_40961.json'])
    config_cells = configs()
    expected_names = {n for n in config_cells if n.startswith('7')}
    assert set(exact) <= expected_names
    if not args.exact_files:
        assert set(exact) == expected_names
    check_unsaturated_7a(config_cells['7a'])
    for name in sorted(exact):
        cells = config_cells[name]
        triples = [B for B in combinations(sorted(cells), 3) if not dot(form(B[0]), cross(form(B[1]), form(B[2])))]
        first, second = next((B, C) for B, C in combinations(triples, 2) if set(B) & set(C))
        [shared] = set(first) & set(second)
        for record in exact[name] + modular[name]:
            if 'grid_lines' in record:
                assert (first, second) == tuple(tuple(map(tuple, B)) for B in record['grid_lines'])
                assert tuple(record['c0']) == shared
        first_roots = ROOTS[first.index(shared)]
        second_roots = ROOTS[second.index(shared)]
        slots = {(chart, nf(r), nf(s), nf(t)) for chart, r, (s, t) in
                 product(('A', 'B'), first_roots, (second_roots, second_roots[::-1]))}
        mod_seen = {choice(r) for r in modular[name]}
        assert len(modular[name]) == len(slots) == 8 and slots == mod_seen
        required = {galois_orbit(s) for s in slots}
        observed = {choice(r) for r in exact[name]}
        assert len(observed) == len(exact[name]) == (8 if name == '7a' else 4)
        assert observed <= slots and {galois_orbit(r) for r in observed} == required
        assert len(required) == 4 and all(len(orbit) == 2 for orbit in required)
        print(name, f'{len(observed)} exact outputs cover all 8 slots in 4 Galois orbits')


if __name__ == '__main__':
    main()
