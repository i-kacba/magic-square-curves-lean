"""Count low-rank quadrics, check the fibre genera, and test a fibre with a fifth tangency."""

from collections import Counter
from itertools import combinations
import json
from math import isqrt, prod

import sympy as sp

from check_lattices import ROOT, load
from check_intersections import CELLS, VECTORS, VARS, cross


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def determinant(a,b,c):
    return dot(a,cross(b,c))


def check_counts():
    configurations = json.loads((ROOT.parent/'invariants/configurations.json').read_text())['configurations']
    stored = load('fibrations')
    for row in configurations:
        if row['k']<7:
            continue
        name = row['name']
        cells = sorted(CELLS.index(tuple(c)) for c in row['cells'])
        triples = [u for u in combinations(cells,3) if not determinant(*(VECTORS[i] for i in u))]
        discriminants = Counter()
        for u in combinations(cells,4):
            diag = [(-1)**i * determinant(*(VECTORS[v] for j,v in enumerate(u) if i!=j)) for i in range(4)]
            if 0 not in diag:
                d = prod(diag)
                discriminants[d>=0 and isqrt(d)**2==d] += 1
        total = len(triples) + 2*sum(discriminants.values())
        rational = len(triples) + 2*discriminants[True]
        genus = 1 + 2**(len(cells)-5)*(len(cells)-6)
        assert [total,rational] == [stored[name]['n_fibrations'],stored[name]['n_fibrations_over_Q']]
        print(name, 'rank-3 / rank-4 / rational rank-4',
              len(triples), sum(discriminants.values()), discriminants[True],
              'fibrations / rational', total,rational, 'genus',genus,
              'stored genus',stored[name]['fibre_genus_rank3'], flush=True)


def fifth_tangency():
    # The Carlson conic has five tangencies among the seven cells of 7d.
    m,S,D = VARS
    f = 3*m*m - 4*(S*S+S*D+D*D)
    M = sp.hessian(f,VARS)/2
    assert M.det() != 0
    N = M.adjugate()
    A = load('xa_7d')['cells']
    chosen = {CELLS.index(c) for c in ((1,0),(-1,0),(0,1),(0,-1))}
    assert all(determinant(*(VECTORS[i] for i in t)) for t in combinations(chosen,3))
    tangent = {i for i in A if (sp.Matrix([VECTORS[i]])*N*sp.Matrix(VECTORS[i]))[0]==0}
    assert tangent == chosen | {CELLS.index((1,1))}
    remaining = set(A)-chosen
    for i,j in combinations(remaining,2):
        p = cross(VECTORS[i],VECTORS[j])
        assert (sp.Matrix([p])*M*sp.Matrix(p))[0] != 0
    print('7d rank-4 fibre: 3m²=4(S²+SD+D²), fifth tangent at (1,1), no crossing of remaining lines.')


if __name__ == '__main__':
    check_counts()
    fifth_tangency()
