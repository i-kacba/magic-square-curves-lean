"""Re-enumerate G1 with rational LDL bounds, using PARI only to shorten the basis."""

import argparse
from ast import literal_eval
from collections import Counter
from fractions import Fraction
from math import isqrt
import os
from pathlib import Path
import subprocess

from flint import fmpq, fmpq_mat, fmpz_mat

from check_lattices import ROOT, TYPES, load


def quadratic_data(g, h):
    n = len(g)
    dg = [sum(a*b for a,b in zip(row,h)) for row in g]
    return dg, [[dg[i]*dg[j]-8*g[i][j] for j in range(n)] for i in range(n)]


def reduced_basis(q):
    g = '[' + ';'.join(','.join(map(str,row)) for row in q) + ']'
    code = f'B=qflllgram({g}); for(i=1,{len(q)}, print(Vec(B[i,])));\\nquit;\\n'.replace('\\n','\n')
    result = subprocess.run([os.environ.get('GP','gp'),'-q','-f'],
                            input=code, capture_output=True, text=True, timeout=30, check=True)
    assert not result.stderr.strip(), result.stderr
    basis = fmpz_mat([literal_eval(row) for row in result.stdout.splitlines()])
    assert abs(basis.det()) == 1
    return basis


def bounded_vectors(matrix, max_norm):
    """Enumerate one of +/-v by descending through the exact LDL decomposition."""
    n = matrix.nrows()
    d = []
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        diag = Fraction(int(matrix[i,i])) - sum(d[k]*mu[k][i]**2 for k in range(i))
        assert diag > 0
        d.append(diag)
        for j in range(i+1,n):
            mu[i][j] = (int(matrix[i,j])-sum(d[k]*mu[k][i]*mu[k][j] for k in range(i)))/diag

    coordinates = [0]*n
    shifts = [Fraction(0)]*n

    def search(i, remaining, nonzero):
        if i < 0:
            if nonzero:
                assert remaining.denominator == 1
                yield tuple(coordinates), max_norm-int(remaining)
            return
        c = shifts[i]
        a,b = c.numerator,c.denominator
        bound = remaining*b*b/d[i]
        radius = isqrt(bound.numerator//bound.denominator)
        start = -((radius+a)//b)
        end = (radius-a)//b
        if not nonzero:
            start = max(start,0)
        for x in range(start,end+1):
            coordinates[i] = x
            if x:
                for j in range(i):
                    shifts[j] += x*mu[j][i]
            yield from search(i-1,remaining-d[i]*(x+c)**2,nonzero or x!=0)
            if x:
                for j in range(i):
                    shifts[j] -= x*mu[j][i]

    yield from search(n-1,Fraction(max_norm),False)


def check(name, reference=None):
    data = load('inv_'+name) if reference is None else reference
    gram = [[int(x) for x in row] for row in data['gram']]
    k = [int(x) for x in data['K']]
    dg, q = quadratic_data(gram,k)
    basis = reduced_basis(q)
    reduced = basis.transpose()*fmpz_mat(q)*basis
    degrees = (fmpz_mat([dg])*basis).tolist()[0]
    E = [tuple(map(int,c['coords'])) for c in data['curves']]
    Eg = (fmpz_mat(E)*fmpz_mat(gram)).tolist()
    basis_rows = basis.tolist()
    candidates = 0
    survivors = []
    tested = 0
    for v,norm in bounded_vectors(reduced,64):
        tested += 1
        d = sum(a*b for a,b in zip(degrees,v))
        if not 1<=abs(d)<=4:
            continue
        square = (d*d-norm)//8
        if square not in (-abs(d), -2-abs(d)):
            continue
        assert norm == d*d-8*square
        candidates += 1
        u = tuple((1 if d>0 else -1)*sum(a*b for a,b in zip(row,v)) for row in basis_rows)
        failing = [i for i,row in enumerate(Eg) if sum(a*b for a,b in zip(row,u)) < 0]
        if all(E[i]==u for i in failing):
            if failing:
                j = failing[0]
                survivors.append((u, abs(d), square, data['curves'][j]['size'], data['curves'][j]['label']))
            else:
                survivors.append((u,abs(d),square,0,'new'))
    if reference is None:
        stored = (ROOT/f'enum_{name}.txt').read_text().splitlines()
        assert candidates == int(stored[0].rsplit(': ',1)[1])
        assert len(survivors) == int(stored[1].rsplit(': ',1)[1])
        assert {u for u,*_ in survivors} == {tuple(literal_eval(row.split('coords ')[1])) for row in stored[2:] if row.startswith('d = ')}
        assert all(size==1 and label in ('components over S','components over D',
                                          'components over S - D','components over S + D')
                   for _,_,_,size,label in survivors)
    print(name, 'vectors up to sign', tested, 'G1 candidates', candidates, 'survivors',
          Counter((deg,square,size,label) for _,deg,square,size,label in survivors), flush=True)


    return candidates, survivors


def extended_7a():
    """Enumerate in the fixed part of the full exhibited 7a lattice."""
    data = load('inv_7a')
    n = len(data['K'])
    half_indices = [5,7,13,14,17,19,21,22,23,24]
    rows = [[fmpq(int(i==j)) for j in range(n)] for i in range(n)]
    rows[half_indices[0]] = [fmpq(int(j in half_indices),2) for j in range(n)]
    basis = fmpq_mat(rows)
    assert basis.det() == fmpq(1,2)
    inv = basis.inv()

    def convert(coords):
        row = (fmpq_mat([list(map(int,coords))])*inv).tolist()[0]
        assert all(x.q==1 for x in row)
        return [int(x.p) for x in row]

    gram = basis*fmpq_mat([list(map(int,row)) for row in data['gram']])*basis.transpose()
    assert gram.det()==2**39 and all(x.q==1 for row in gram.tolist() for x in row)
    data['gram'] = [[int(x.p) for x in row] for row in gram.tolist()]
    data['K'] = convert(data['K'])
    for c in data['curves']:
        c['coords'] = convert(c['coords'])
    candidates,survivors = check('7a (fixed part)',data)
    assert candidates == 888 and len(survivors) == 32
    assert all(deg==2 and square==-4 and size==1 and label in ('components over S','components over D')
               for _,deg,square,size,label in survivors)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('types', nargs='*', choices=TYPES)
    args = parser.parse_args()
    for name in args.types or TYPES:
        check(name)

    if '7a' in (args.types or TYPES):
        extended_7a()
