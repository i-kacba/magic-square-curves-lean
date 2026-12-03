"""Recompute the node-cover dimensions by sparse restriction matrices."""
from collections import Counter
from itertools import combinations
from json import loads
from math import comb, isqrt
from pathlib import Path

ROOT = Path("surfaces/invariants")
P = 10009


def read(name):
    return loads((ROOT/(name+".json")).read_text())


def independent_cells(triples):
    """Choose one different cell per triple."""
    def extend(chosen):
        if len(chosen) == len(triples):
            return chosen
        for c in reversed(triples[len(chosen)]):
            if c not in chosen:
                answer = extend((*chosen, c))
                if answer:
                    return answer
        return None
    return extend(())


def family(cells):
    """Return all arithmetic progressions of three selected cells."""
    return {frozenset((a,b,c)) for a,b,c in combinations(cells,3)
            if any(tuple(a0+c0 for a0,c0 in zip(a,c)) == tuple(2*x for x in b)
                   for a,b,c in ((a,b,c), (b,a,c), (a,c,b)))}


def plane_monomials(n):
    return [(a,b,n-a-b) for a in range(n+1) for b in range(n-a+1)]


def restriction(cells, triples, d):
    index = {v:k for k,v in enumerate(cells)}
    chosen = independent_cells(triples)
    assert chosen
    iunit = next(a for a in range(P) if a*a % P == P-1)
    sqrt2 = next(a for a in range(P) if a*a % P == 2)
    linear = []
    for (a,b,c), cp in zip(triples, chosen):
        assert tuple(a0+c0 for a0,c0 in zip(a,c)) == tuple(2*x for x in b)
        if cp == b:
            r,s,scale = a,c,iunit
        else:
            r,s,scale = (c if cp == a else a),b,sqrt2
        # The eliminated root is x_r = scale*x_s on l_cp=0.
        linear.append((cp, 1<<index[cp], 1<<index[r], 1<<index[s], s, scale))
    monomials = {n:plane_monomials(n) for n in range(d//2+1)}
    pivots = {}
    source_dim = 0
    for degree in range(d%2,d+1,2):
        for parity in combinations(range(len(cells)),degree):
            bit = sum(1<<j for j in parity)
            for a,b,_ in monomials[(d-degree)//2]:
                source_dim += 1
                col = {}
                for row,(cp,cbit,rbit,sbit,s,scale) in enumerate(linear):
                    if bit & cbit:
                        continue
                    i,j = cp
                    powers = {b+e:comb(a,e)*(-i)**e*(-j)**(a-e) for e in range(a+1)}
                    target = bit
                    if bit & rbit:
                        target ^= rbit | sbit
                        powers = {e:v*scale for e,v in powers.items()}
                        if bit & sbit:
                            # x_s^2 = (s_i-i) S + (s_j-j) D.
                            terms = {e:powers.get(e,0)*(s[1]-j) + powers.get(e-1,0)*(s[0]-i)
                                     for e in range(b,b+a+2)}
                            powers = terms
                    col.update({(row,target,e):v % P for e,v in powers.items() if v % P})
                while col:
                    lead = min(col)
                    pivot = pivots.get(lead)
                    coef = col[lead]
                    if pivot is None:
                        inv = pow(coef,-1,P)
                        pivots[lead] = {key:value*inv % P for key,value in col.items()}
                        break
                    for key,v in pivot.items():
                        new = (col.get(key,0) - coef*v) % P
                        if new:
                            col[key] = new
                        else:
                            col.pop(key,None)
    return source_dim, len(pivots)


def main():
    assert all(P % a for a in range(2,isqrt(P)+1))
    conf = {r["name"]:[tuple(x) for x in r["cells"]] for r in read("configurations")["configurations"]}
    inv = {r["name"]:r for r in read("invariants")}
    for name,rows in sorted(read("node_covers").items()):
        A = conf[name]
        k = len(A)
        triples = family(A)
        seen = set()
        verified = Counter()
        for row in rows:
            S = [tuple(tuple(x) for x in t) for t in row["S"]]
            subset = frozenset(frozenset(t) for t in S)
            assert subset <= triples and subset not in seen and len(S) % 2 == 0
            seen.add(subset)
            d = k-6+len(S)//2
            n = len(S)*2**(k-4)
            assert d == row["d"] and n == row["branch_nodes"]
            h0, rank = restriction(A,S,d)
            kernel = h0-rank
            chi,pg = inv[name]["chi"],inv[name]["pg"]
            assert kernel == row["h0_IW_d"] == chi-n//4
            assert row["q"] == 0
            assert row["pg_Z"] == pg+kernel and row["chi_Z"] == 2*chi-n//4
            assert row["K2_Z"] == 2*inv[name]["K2"] and row["c2_Zres"] == 2*inv[name]["c2"]-3*n
            verified[(len(S),kernel)] += 1
        if k == 7:
            assert len(seen) == 2**(len(triples)-1)-1
        print(name,len(rows),"certificates", sorted(verified.items()),flush=True)


if __name__ == "__main__":
    main()
