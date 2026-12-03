"""Reproduce the exact elliptic-quotient certificates and the four Picard numbers."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys

from sympy import Poly, factorint

sys.path.insert(0, str(Path(__file__).resolve().parent))
from elliptic import DIMENSIONS, elliptic_traces
from frobenius import ROOT, characteristic_candidates, field_table_module


CHECKS = {
    '8a+': {
        11: ([12, -252], 4, None),
    },
    '8a-': {
        7: ([3, -107, 723], 4, 30),
        11: ([-9, -3, 1791], 4, 59),
    },
    '8b+': {
        19: ([12, 68], 4, None),
    },
    '8b-': {
        11: ([2, -266, -2254], 6, None),
    },
    '8c+': {
        7: ([-11, 149, -1499], 2, 6),
        11: ([-3, 317, 3669], 2, 2),
    },
}


def square_class(value):
    """Positive square class of a nonzero rational."""
    numerator, denominator = value.as_numer_denom()
    out = 1
    for p, exponent in factorint(abs(int(numerator)*int(denominator))).items():
        if exponent % 2:
            out *= p
    return out


def check_traces(recount):
    data = json.loads(Path(__file__).with_name('certificates.json').read_text())
    if recount:
        field = field_table_module()
        calls = {(p, r) for checks in CHECKS.values()
                 for p, (expected, _, _) in checks.items() for r in range(1, len(expected)+1)}
        cache = {(p, r): elliptic_traces(field, p, r) for p, r in sorted(calls)}
    for piece, checks in CHECKS.items():
        for p, (expected, degree, disc) in checks.items():
            traces = data[piece][str(p)]
            if recount:
                assert traces == [cache[p, r][piece] for r in range(1, len(expected)+1)]
            assert traces == expected
            candidates = list(characteristic_candidates(p, traces, DIMENSIONS[piece]))
            assert len(candidates) == 1
            poly = candidates[0]
            noncyclotomic = Poly(1, *poly.gens, domain=poly.domain)
            for factor, exponent in poly.factor_list()[1]:
                if not factor.is_cyclotomic:
                    assert any(c.q != 1 for c in factor.monic().all_coeffs())
                    noncyclotomic *= factor.monic()**exponent
            assert noncyclotomic.degree() == degree
            if disc is not None:
                assert square_class(noncyclotomic.eval(1)*noncyclotomic.eval(-1)) == disc
            print(piece, p, traces, poly.factor_list()[1], 'disc class', disc, flush=True)


def check_composition():
    ranks = dict(zip(
        ('6a', '6b', '6c', '6d', '6e', '6f', '6g', '6h', '6i', '6j', '6k', '6l', '6m', '6n', '6o', '6p'),
        (20, 19, 20, 20, 18, 19, 18, 19, 19, 19, 20, 19, 19, 18, 20, 20),
    ))
    path = ROOT / 'surfaces/invariants/configurations.json'
    configs = {row['name']: row for row in json.loads(path.read_text())['configurations']}
    orbit = {frozenset(map(tuple, subset)): name for name, row in configs.items()
             if row['k'] == 6 for subset in row['orbit']}
    eight_ranks = {'8a': 9, '8b': 10, '8c': 8}
    for name in ('8a', '8b', '8c', '9a'):
        cells = list(map(tuple, configs[name]['cells']))
        counts = Counter(orbit[frozenset(group)] for group in combinations(cells, 6))
        six_sum = sum(count*(22-ranks[type_name]) for type_name, count in counts.items())
        eight_sum = eight_ranks[name] if name != '9a' else sum(
            len(configs[type_name]['orbit'])*rank for type_name, rank in eight_ranks.items()
        )
        b2 = 254 if name != '9a' else 766
        print(name, 'six-line sum', six_sum, 'eight-line sum', eight_sum, 'rho', b2-six_sum-eight_sum)
        assert b2-six_sum-eight_sum == {'8a': 164, '8b': 157, '8c': 150, '9a': 426}[name]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recount', action='store_true', help='recompute finite-field traces before checking')
    args = parser.parse_args()
    check_traces(args.recount)
    check_composition()
