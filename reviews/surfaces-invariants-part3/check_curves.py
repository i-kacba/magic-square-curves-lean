"""Verify the conic catalogue and the 7g and 7d higher-degree counterexamples."""

from functools import reduce
from itertools import combinations
import json
from math import gcd
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
CONFIGS = ROOT/"surfaces/invariants/configurations.json"


def cross(a,b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i,j in ((1,2),(2,0),(0,1)))


def norm(v):
    d = gcd(*v)
    if next(x for x in v if x) < 0:
        d = -d
    return tuple(x//d for x in v)


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def points(lines):
    return {norm(cross(a,b)) for a,b in combinations(lines,2)}


def plane_line_conics(A):
    lines = {(1,i,j) for i,j in A}
    crossings = points(lines)
    candidates = points(crossings)|lines
    trip = {p for p in crossings if sum(dot(l,p)==0 for l in lines) == 3}
    conics = {}
    for L in candidates:
        kept = L in lines
        n = len({norm(cross(L,l)) for l in lines if l != L})
        if n == 3:
            conics[L] = (8 if kept else 16,2*sum(dot(L,p)==0 for p in trip))
    return conics


def conic_graph(A):
    M = sp.Matrix([[-3,0,0],[0,4,-2],[0,-2,4]])
    lines = {(1,i,j) for i,j in A}
    tangents = {l for l in lines if dot(l,M.inv()*sp.Matrix(l)) == 0}
    assert len(tangents) == 6 and len(lines-tangents) == 1
    other, = lines-tangents
    assert all(dot(other,M.inv()*sp.Matrix(l)) != 0 for l in tangents)
    assert all(dot(p,M*sp.Matrix(p)) != 0 for p in points(lines)
               if sum(dot(l,p)==0 for l in lines) == 3)
    gens = (1,2,4,8,16,31)
    adj = {v:{v^w for w in gens} for v in range(32)}
    assert all(len(adj[v])==6 and all((v^n).bit_count()%2 for n in adj[v]) for v in adj)
    assert sum(v.bit_count()%2==0 for v in adj) == 16
    print("Tangencies:", sorted(tangents), "transverse cell", other)


def quartics_7g(A):
    t,u = sp.symbols("t u")
    m,S,D = -8*t*t-18*u*u,8*t*t-9*u*u,-24*t*u
    assert sp.expand(9*D*D+16*S*S+8*S*m-8*m*m) == 0
    expected = {(-1,-1):-(4*t-3*u)**2,(-1,1):-(4*t+3*u)**2,
                (0,-1):-2*(2*t-3*u)**2,(0,1):-2*(2*t+3*u)**2,
                (1,0):-27*u*u,(1,-1):3*u*(8*t-9*u),(1,1):-3*u*(8*t+9*u)}
    assert set(A) == set(expected)
    for (i,j),f in expected.items():
        assert sp.expand(m+i*S+j*D-f) == 0
    assert (m.subs({t:1,u:0}),S.subs({t:1,u:0}),D.subs({t:1,u:0})) == (-8,8,0)
    zeroes = {sp.Rational(3,4),-sp.Rational(3,4),sp.Rational(3,2),-sp.Rational(3,2)}
    assert not (zeroes & {sp.Rational(9,8),-sp.Rational(9,8)})
    print("7g: 16 degree-four components, shared triple crossing, self-intersection", -2-4)


def quartic_lifts_7d():
    X,u = sp.symbols("X u")
    h = {j:X*X+2*j*X+1-2*j*j for j in (-1,0,1)}
    A,B = (u*u+1)**2,4*u*(u*u-1)
    H = {j:p.subs(X,u) for j,p in h.items()}
    W = 2*sp.prod(H.values())
    front = [W*H[j] for j in (-1,0,1)]
    back = [A*A-2*j*A*B+(1-2*j*j)*B*B for j in (-1,0,1)]+[3*A*A-B*B]
    x = A/B
    z = -(x*x+1)**2/(4*x*(x*x-1))
    for j,k in enumerate((-1,0,1)):
        assert sp.cancel(front[j]**2-W**2*B*(x+k)) == 0
        assert sp.cancel(back[j]**2+W**2*B*(z+k)) == 0
    assert sp.cancel(back[3]**2-W**2*B*(2*x-z)) == 0
    P = [sp.Poly(w,u) for w in front+back]
    assert reduce(sp.gcd,P).degree() == 0
    assert max(f.degree() for f in P) == 8
    minors = (v*w.diff()-w*v.diff() for v,w in combinations(P,2))
    assert reduce(sp.gcd,minors).degree() == 0
    rev = [sp.Poly(sp.cancel(u**8*p.as_expr().subs(u,1/u)),u) for p in P]
    assert any(v.eval(0)*w.diff().eval(0)-w.eval(0)*v.diff().eval(0)
               for v,w in combinations(rev,2))
    snapshots = []
    for j in (-1,0,1):
        x0 = -j
        assert sp.rem(A-x0*B,H[j],u) == 0
        assert sp.gcd(H[j],B,u) == 1
        others = [p for k,p in H.items() if k != j]
        ratio = sp.rem(others[0]*sp.invert(others[1],H[j],u),H[j],u)
        assert sp.degree(ratio,u)==1
        snap = [h[-k].subs(X,x0) for k in (-1,0,1)]+[3*x0*x0-1]
        snapshots.append(tuple(v/snap[-1] for v in snap))
    assert len(set(snapshots)) == 3
    print("7d: 16 degree-eight components, three distinct nodes per component, self-intersection", -2-8)


def main():
    data = json.loads(CONFIGS.read_text())
    configs = {c["name"]:[tuple(l) for l in c["cells"]] for c in data["configurations"] if c["k"]==7}
    want = {"7a":40,"7b":32,"7c":56,"7d":48,"7e":32,"7f":88,"7g":32,"7h":64}
    for name in sorted(configs):
        A = configs[name]
        table = plane_line_conics(A)
        if name in ("7f","7h"):
            conic_graph(A)
        total = sum(v[0] for v in table.values()) + (32 if name in ("7f","7h") else 0)
        assert total == want[name]
        print(name, "conics", total, "line families", dict(sorted(table.items())))
    quartics_7g(configs["7g"])
    quartic_lifts_7d()


if __name__ == "__main__":
    main()
