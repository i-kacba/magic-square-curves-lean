"""Verify exact parametrisations and identify their classes in the census."""
from itertools import combinations

import sympy as sp

from check_small import GRID, cross, determinant, dot, equivalent, good_chart, records
from check_lifting import degree, roots

s,t,m,S,D = sp.symbols("s t m S D")
q2,q3 = sp.sqrt(2),sp.sqrt(3)


def cells_of(x):
    return tuple(sorted(x))


def plane(root):
    marked = next(B for B in combinations(root,3) if determinant(B))
    a,b,c = [(1,*u) for u in marked]
    dual = (cross(b,c),cross(c,a),cross(a,b))
    power = [sp.expand(root[c]**2) for c in marked]
    msd = tuple(sp.expand(sum(r[k]*f for r,f in zip(dual,power))/dot(a,dual[0])) for k in range(3))
    for (i,j),f in root.items():
        assert sp.expand(msd[0]+i*msd[1]+j*msd[2]-f*f)==0
    return msd


def hourglass(name):
    u,v,z = sp.symbols("u v z")
    root = {(-1,0):u,(-1,1):v,(0,-1):-q3*u+v,(0,1):-u+q3*v,
            (1,-1):2*u-q3*v,(1,0):q3*u-2*v}
    msd = plane(root)
    if name=="6p":
        return root, (u,v)
    c,w = ((0,0),q3-1) if name=="7f" else ((1,1),2-q3)
    L = msd[0]+c[0]*msd[1]+c[1]*msd[2]-z*z
    assert sp.expand(L.subs({u:1,v:1,z:w}))==0
    Q = L.subs({u:s,v:t,z:0})
    B = L.subs({u:1+s,v:1+t,z:w})-Q
    mapping = {u:sp.expand(Q-s*B),v:sp.expand(Q-t*B),z:sp.expand(w*Q)}
    root[c] = z
    return {c:sp.expand(f.subs(mapping,simultaneous=True)) for c,f in root.items()},(s,t)


def conic_7g():
    H = s*s+t*t
    a = q3*(s*s+2*s*t-t*t)
    b = q3*(-s*s+2*s*t+t*t)
    u,v = H*H,sp.expand((b*b-a*a)/8)
    assert sp.expand(a*a+b*b-6*u)==0
    return {(-1,-1):u-2*v,(-1,1):u+2*v,(0,-1):q2*(u-v),(0,1):q2*(u+v),
            (1,-1):H*a,(1,0):q3*u,(1,1):H*b}


def quartic_7d():
    def H(j):
        return s*s + 2*j*s*t + (1-2*j*j)*t*t
    B = 2*H(-1)*H(0)*H(1)
    W,N = 4*s*t*(s*s-t*t),(s*s+t*t)**2
    root = {(0,j): B*H(j) for j in (-1,0,1)}
    # Reflect S from the A2 frame to the census frame.
    root.update({(1,j):sp.I*(N*N-2*j*N*W+(1-2*j*j)*W*W) for j in (-1,0,1)})
    root[(-1,0)] = 3*N*N-W*W
    return root


def bremner():
    # Bremner II, equations (9)-(10), using the board layout from NAMES.md.
    cs = [(-1,-1),(-1,1),(0,-1),(0,1),(1,-1),(1,1)]
    cf = [(1,0,4,12,-9),(1,-4,-4,0,-9),(1,2,2,-6,9),
          (1,-2,2,6,9),(1,4,-4,0,-9),(1,0,4,-12,-9)]
    return {c:sum(a*s**j*t**(4-j) for j,a in enumerate(f)) for c,f in zip(cs,cf)}


def check_symbolic(f,Q,variables):
    assert sp.expand(Q.subs(dict(zip((m,S,D),f)),simultaneous=True))==0
    F = [sp.Poly(f[0]+i*f[1]+j*f[2],*variables,extension=True) for i,j in GRID]
    for a,b in combinations(F,2):
        assert a and b and sp.expand(a.as_expr()*b.LC()-b.as_expr()*a.LC())!=0


def reduce(msd,variables,p,gens):
    spec = {}
    for g,v in gens:
        x = next((i for i in range(1,p) if i*i%p==v%p),None)
        if x is None:
            return None
        spec[g]=x
    a,b = variables
    n = sp.Poly(msd[0],a,b).total_degree()
    out = []
    for f in msd:
        q = sp.Poly(f.subs(spec,simultaneous=True),a,b)
        row = []
        for i in range(n+1):
            c = q.coeff_monomial(a**i*b**(n-i))
            num,den = map(int,c.as_numer_denom())
            row.append(num*pow(den,-1,p)%p)
        out.append(tuple(row))
    return tuple(out)


def lookup(name,root,variables,gen,primes,A_rows,eq=None):
    f = plane(root)
    if eq is not None:
        check_symbolic(f,eq,variables)
    A = cells_of(root)
    for p in primes:
        q = reduce(f,variables,p,gen)
        d = sp.Poly(f[0],*variables).total_degree()//2
        row = A_rows[name,p,d]
        assert cells_of(map(tuple,row["cells"]))==A
        if q is None:
            assert not row["classes"]
            print(name,p,d,"no class at this nonsplitting prime",flush=True)
            continue
        assert good_chart(q,p)
        actual = [tuple(tuple(x[k]) for k in ("m","S","D")) for x in row["classes"]]
        matches = [a for a in actual if equivalent(q,a,A,p)]
        assert len(matches)==1, (name,p,d)
        assert degree(roots(A,matches[0],p),p)==1
        print(name,p,d,"exact model recovered in",len(actual),"classes",flush=True)


def main():
    rec = {(r["name"],r["p"],r["d"]):r
           for filename in ("census_6.jsonl","census_7to9.jsonl") for r in records(filename)}
    Gamma = 4*(S*S-S*D+D*D)-3*m*m
    assert sp.expand((4*S-3*m-2*D)**2-12*(m-S)*(m-S+D)-Gamma)==0
    phi = (2*s*s-2*s*t+2*t*t,-s*s-2*s*t+2*t*t,s*s-4*s*t+t*t)
    a,b,c = phi
    vals = [sp.expand(a+i*b+j*c) for i,j in ((-1,0),(0,1),(1,-1),(-1,1),(0,-1),(1,0))]
    assert vals==list(map(sp.expand,(3*s*s,3*(s-t)**2,3*t*t,(2*s-t)**2,(s+t)**2,(s-2*t)**2)))
    assert sp.expand(Gamma.subs(dict(zip((m,S,D),phi)),simultaneous=True))==0
    for name in ("6p","7f","7h"):
        root,variables = hourglass(name)
        lookup(name,root,variables,((q3,3),),
               (5,7,11,13) if name=="6p" else (5,7,11,13,23,73),rec,Gamma)
    lookup("6k",bremner(),(s,t),(),(5,7,11,13),rec)
    lookup("7g",conic_7g(),(s,t),((q2,2),(q3,3)),(5,7,11,13,17,19,23,73),
           rec,8*m*m-8*m*S-16*S*S-9*D*D)
    lookup("7d",quartic_7d(),(s,t),((sp.I,-1),),(5,13),rec,
           D**4-4*D*D*S*m-2*D*D*m*m+4*S*m**3+5*m**4)


if __name__=="__main__":
    main()
