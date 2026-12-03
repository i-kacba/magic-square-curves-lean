"""Check Proposition 19's table against independent character-space orbits."""
from collections import Counter
from itertools import combinations
from json import loads
from pathlib import Path
from sys import path

import sympy as sp
from sympy.parsing.sympy_parser import implicit_multiplication_application, parse_expr, standard_transformations

path.insert(0, str(Path(__file__).resolve().parents[1] / 'quotients'))
from check_catalogue import ACTIONS, CROSSINGS, FORMS, GRID, bases, building_data, key, span


m, S, D, P, Q = sp.symbols('m S D P Q')
VARS = dict(m=m, S=S, D=D, P=P, Q=Q)
FORMS_BY_NAME = {m+i*S+j*D: k for k, (i, j) in enumerate(GRID)}
RHO = {name: n for n, names in (
    (20, '6a 6c 6d 6k 6o 6p'), (19, '6b 6f 6h 6i 6j 6l 6m'),
    (18, '6e 6g 6n')) for name in names.split()}


def parse(text):
    return parse_expr(text.strip(), local_dict=VARS, transformations=standard_transformations + (implicit_multiplication_application,))


def mask(cells):
    return sum(1 << k for k in cells)


def line(text):
    return FORMS_BY_NAME[parse(text.strip().removeprefix('(').removesuffix(')'))]


def square_in_QPQ(f):
    const, factors = sp.factor_list(f, P, Q)
    return (const > 0 and sp.integer_nthroot(int(const.p), 2)[1]
            and sp.integer_nthroot(int(const.q), 2)[1]
            and all(e % 2 == 0 for _, e in factors))


def normal_forms(A, rows, six_names):
    orbit_reps = set()
    stabiliser = [g for g in ACTIONS if g[A] == A]
    for parts in rows:
        _, M_text, pencils, conditions, rho_text = parts
        M = line(M_text.split(' (')[0])
        pa, pb = [[line(form) for form in pencil.split('/')] for pencil in pencils.split(',')]
        a1, a2 = pa
        b1, b2 = pb
        remaining = sorted(k for k in range(9) if A >> k & 1 and k not in (*pa, *pb, M))
        c1, c2 = remaining
        words = ((a1, a2), (b1, b2), (M, a2), (M, b2), (c1, a2, M, b2), (c2, a2, M, b2))
        words = list(map(mask, words))
        assert len(span(words)) == 64
        W = span([words[i] for i in (0, 1, 4, 5)])
        rep = key(W, stabiliser)
        assert rep not in orbit_reps
        orbit_reps.add(rep)
        pt = (sp.Matrix(FORMS[a1])-P*sp.Matrix(FORMS[a2])).cross(
            sp.Matrix(FORMS[b1])-Q*sp.Matrix(FORMS[b2]))
        radicands = [P, Q] + [parse(q) for q in conditions.split(',')]
        for word, claimed in zip(words, radicands):
            product = sp.prod(pt.dot(sp.Matrix(FORMS[k])) for k in range(9) if word >> k & 1)
            assert square_in_QPQ(sp.expand(product*claimed)), (parts, word, claimed)
        rho, config = rho_text.rstrip(')').split(' (')
        (T,) = (T for T in W if T.bit_count() == 6)
        assert six_names[T] == config.strip('`') and RHO[six_names[T]] == int(rho)
        q4 = [p for p, cells in CROSSINGS.items() if mask(cells) & A == mask(cells)
              and len(cells) == 3 and all(not (T & mask(cells)).bit_count() % 2 for T in W)]
        if len(q4) == 3:
            assert any(CROSSINGS[p] == {M, c1, c2} for p in q4)
            assert mask((M, c1)) ^ words[2] ^ words[3] in W
    return orbit_reps


def main():
    quotients = Path('surfaces/quotients')
    configs = loads(Path('surfaces/invariants/configurations.json').read_text())['configurations']
    six = {mask(GRID.index(tuple(c)) for c in orbit): entry['name'] for entry in configs
           if entry['name'].startswith('6') for orbit in entry['orbit']}
    table = [l.strip('|').strip().strip('|').split('|')
             for l in (quotients / 'PART3.md').read_text().splitlines() if l.startswith('| `7')]
    table = [[s.strip() for s in row if s.strip()] for row in table]
    for entry in configs:
        name = entry["name"]
        if not name.startswith("7"):
            continue
        A = (mask(GRID.index(tuple(c)) for c in entry["cells"]) if name != "7b"
             else 511 ^ mask((1, 2)))
        stabiliser = [g for g in ACTIONS if g[A] == A]
        found = set()
        counts = Counter()
        for basis in bases(A):
            r = len(basis)
            if r not in (3, 4) or (r == 3 and name != '7b'):
                continue
            W = span(basis)
            rep = tuple(sorted(W))
            if rep != key(W, stabiliser):
                continue
            inv, support, q4 = building_data(basis, W)
            if support != A or 'non-minimal' not in inv['kind']:
                continue
            counts[r, inv['kind']] += 1
            extra = []
            for p, cells in CROSSINGS.items():
                B = mask(cells) & A
                if len({T & B for T in W}) < 2**B.bit_count():
                    extra.append(p)
            if r == 4:
                assert inv['kind'] == 'K3 (non-minimal)' and set(extra) == set(q4)
                assert inv['sings']['Q4'] == 4*len(q4)
                found.add(rep)
            elif inv['kind'] == 'K3 (non-minimal)':
                assert len(set(extra) - set(q4)) == 2
        assert found == normal_forms(A, [r for r in table if r[0] == '`'+name+'`'], six)
        if name == '7b':
            assert counts[3, 'K3 (non-minimal)'] == 30
            assert counts[3, 'Enriques (non-minimal)'] == 4
        print(name, dict(sorted(counts.items())))


if __name__ == '__main__':
    main()
