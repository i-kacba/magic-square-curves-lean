"""Recompute the finite arithmetic used in the Picard errata."""

from collections import Counter
import json
from itertools import product
from math import prod

from check_lattices import ROOT, load


def chi_sum(p, f):
    char = [-1]*p
    for x in range(p):
        char[x*x%p] = 1
    char[0] = 0
    return (sum(char[f(1,x,y)%p] for x,y in product(range(p),repeat=2))
            + sum(char[f(0,1,y)%p] for y in range(p)) + char[f(0,0,1)%p])


def main():
    types = {c['name']: c['cells'] for c in json.loads(
        (ROOT.parent/'invariants/configurations.json').read_text())['configurations']}
    traces = {
        name:chi_sum(5, lambda m,s,d:prod(m+i*s+j*d for i,j in types[name]))
        for name in ('6f','6j')
    }
    assert traces == {'6f':2, '6j':-2}
    counts = Counter(curve['type'] for v in load('split_curves').values() for curve in v['curves'])
    assert counts == {'line':23,'conic':68}
    print('Six-line trace correction at 5:',traces,'split records',counts)

    f = lambda u,v,z:u*v*(u-v)*(u-z)*((u-v-z)**2-4*v*z)
    data = load('octic_twisted')['8c']
    table = []
    for p in (5,7,11,13,17,19,23,29,31,37,41,43):
        row = data[f'{p}^1']
        four_trace = row['id']-row['S->-S']+row['D->-D']-row['S,D->-S,-D']
        assert four_trace==4*chi_sum(p,f)
        table.append(four_trace//4)
    assert table == [-3,3,-3,-9,17,-17,9,21,27,-1,9,39]
    print('Sextic plane traces agree with the signed projector:',table)
    assert 2*5**2-(2**2-2*5**2)==16*6
    assert 2*11**2-((-14)**2-2*11**2)==144*2
    print('Artin–Tate square classes at extension degree two: -6, -2')


if __name__ == '__main__':
    main()
