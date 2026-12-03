"""Verify exact generic map degrees and local obstruction certificates."""
from collections import Counter
from itertools import combinations

from flint import nmod_mpoly_ctx

from check_small import base_free, conv, cross, dot, good_chart, mix, records


def square_root(f,p):
    a = next(i for i,v in enumerate(f) if v)
    assert a%2==0
    r = next(i for i in range(1,p) if i*i%p==f[a])
    out = [0]*(a//2)+[r]
    for k in range(len(out),(len(f)+1)//2):
        slow = sum(x*out[k+a//2-j] for j,x in enumerate(out) if 0<=k+a//2-j<len(out))
        out.append((f[k+a//2]-slow)*pow(2*r,-1,p)%p)
    assert conv(out,out,p)==f
    return tuple(out)


def roots(A,msd,p):
    return [square_root(mix(list(zip((1,*c),msd)),p),p) for c in A]


def degree(roots,p):
    ctx = nmod_mpoly_ctx.get(("V","U"),p)
    V,U = ctx.gens()
    def at(f,u):
        return sum(a*u**j for j,a in enumerate(f) if a)
    f0,g0 = at(roots[0],U),at(roots[0],V)
    g = ctx.constant(0)
    for f in roots[1:]:
        h = f0*at(f,V)-g0*at(f,U)
        if h.is_zero():
            continue
        g = h if g.is_zero() else g.gcd(h)
    assert not g.is_zero()
    return g.degrees()[0]


def echelon(M,p,ncols=None,prime=None):
    if not M:
        return [],[]
    v = [list(row) for row in M]
    n = len(v[0]) if ncols is None else ncols
    identifiers = list(range(len(v)))
    pivots = []
    base = p if prime is None else prime
    for j in range(n):
        r = len(pivots)
        i = next((i for i in range(r,len(v)) if v[i][j]%base),None)
        if i is None:
            continue
        v[r],v[i] = v[i],v[r]
        identifiers[r],identifiers[i] = identifiers[i],identifiers[r]
        u = pow(v[r][j],-1,p)
        v[r] = [u*x%p for x in v[r]]
        for i,row in enumerate(v):
            if i!=r and row[j]%p:
                v[i] = [(x-row[j]*y)%p for x,y in zip(row,v[r])]
        pivots.append(j)
        if len(pivots)==len(v):
            break
    return [v,identifiers],pivots


def linear_relations(A):
    vec = [(1,*c) for c in A]
    for indices in combinations(range(len(A)),3):
        a,b,c = [vec[i] for i in indices]
        det = dot(a,cross(b,c))
        if det:
            break
    B = [cross(b,c),cross(c,a),cross(a,b)]
    out = []
    for i,c in enumerate(vec):
        if i in indices:
            continue
        row = [0]*len(A)
        row[i] = det
        for j,r in zip(indices,B):
            row[j] = -dot(r,c)
        out.append(row)
    return out


def deformation(A,current,p,expected):
    k = len(A)
    h = len(current[0])
    d = h-1
    n = h*k
    relation = linear_relations(A)
    x0 = [a for f in current for a in f]
    def quad(x,mod):
        f = [conv(x[i:i+h],x[i:i+h],mod) for i in range(0,n,h)]
        return [v for a in relation for v in mix(list(zip(a,f)),mod)]
    def jac(x,mod):
        X = [x[i:i+h] for i in range(0,n,h)]
        return [[(2*a*f[t-j])%mod if 0<=t-j<h else 0
                 for a,f in zip(L,X) for j in range(h)]
                for L in relation for t in range(2*d+1)]
    gauge = [[a for f in current for a in mode(f)] for mode in (
        lambda f:f,
        lambda f:(i*f[i] for i in range(h)),
        lambda f:((d-i)*f[i] for i in range(h)),
        lambda f:((i+1)*f[i+1] if i<d else 0 for i in range(h)),
        lambda f:((d-i+1)*f[i-1] if i else 0 for i in range(h)),
    )]
    J = jac(x0,p)
    assert all(r==0 for r in quad(x0,p))
    assert all(dot(a,b)%p==0 for a in J for b in gauge)
    _,fixed = echelon(gauge,p)
    free = [j for j in range(n) if j not in fixed]
    rJ = len(echelon(J,p)[1])
    assert len(fixed)==expected["gauge_rank"]==4 and n-rJ==expected["tangent_dim"]
    Jf = [[row[i] for i in free] for row in J]
    (R,indices),pivot = echelon(Jf,p)
    assert len(pivot)==rJ
    if rJ==len(free)-1:
        assert expected["second_order"]
        z = next(j for j in range(len(free)) if j not in pivot)
        v = [0]*n
        v[free[z]] = 1
        for i,a in enumerate(pivot):
            v[free[a]] = -R[i][z]%p
        assert all(dot(row,v)%p==0 for row in J)
        e = [r//p for r in quad(x0,p*p)]
        g = quad(v,p)
        aug = [a+[b,c] for a,b,c in zip(Jf,e,g)]
        _,cols = echelon(aug,p)
        assert cols[-2:]==[len(free),len(free)+1] and len(cols)==rJ+2
        (eliminated,_),_ = echelon(aug,p,len(free))
        pair = [r[-2:] for r in eliminated[rJ:]]
        print("13-adic 7g degree 8", "tangent", n-rJ, "cokernel",len(J)-rJ,
              "augmented rank",len(cols),"cokernel coordinates (e,g)",pair,flush=True)
        return "second order"
    assert rJ==len(free)
    x = x0[:]
    for mod in (p*p,p**3):
        chosen = indices[:rJ]
        F = quad(x,mod)
        K = jac(x,mod)
        M = [[K[r][c] for c in free]+[-F[r]] for r in chosen]
        (sol,_),cols = echelon(M,mod,len(free),prime=p)
        assert len(cols)==len(free)
        for j,c in enumerate(free):
            x[c] = (x[c]+sol[j][-1])%mod
        assert all(quad(x,mod)[r]==0 for r in chosen)
    r = quad(x,p**3)
    val = min(3 if a==0 else 2 if a%(p*p)==0 else 1 for a in r)
    assert val == min(expected["residual_min_valuation"],3)
    return val


def key(row):
    return row["name"],row["p"],row["d"]


def coeffs(row):
    return tuple(tuple(row[k]) for k in ("m","S","D"))


def check_chart_bounds(cases,cutoffs,data):
    table = {
        "7a":[10,9,8,8,7,7,6,5], "7b":[10,6,8,8,7,7,6,5], "7c":[10,4,6,8,7,7,6,5],
        "7d":[7,4,8,7,4,7,6,5], "7e":[4,8,8,8,4,7,6,5], "7f":[10,6,1,1,4,7,1,1],
        "7g":[6,8,6,8,7,7,3,3], "7h":[6,4,1,1,7,7,1,1], "8a":[10,9,8,8,7,7,6,5],
        "8b":[10,9,8,8,7,7,6,5], "8c":[10,9,6,8,7,7,6,5],"9a":[10,9,8,8,7,7,6,5],
    }
    for name in sorted(table):
        bounds = []
        for p,cutoff in cutoffs.items():
            d0 = cutoff
            for d in range(1,cutoff+1):
                k = name,p,d
                row = cases[k]
                found = row["classes"]
                if found or row["summary"].get("planarRaw"):
                    assert not row["summary"].get("planarRaw")
                    entries = [data[k,coeffs(c)] for c in found]
                    assert all(c["mu"]==1 for c in entries)
                    d0 = d-int(any(c["lifts_to_precision"] for c in entries))
                    break
            bounds.append(d0)
        assert bounds==table[name]
    print("All 96 good-chart bounds reproduced",flush=True)


def main():
    cases = {}
    for row in records("census_7to9.jsonl"):
        assert row["status"]=="ok"
        n = len(row["classes"])
        assert n==row["summary"]["nondegClasses"] and all(c["nondeg"] for c in row["classes"])
        if key(row) in cases:
            assert row["classes"]==cases[key(row)]["classes"]
        cases[key(row)] = row
    cutoffs = dict(zip((5,7,11,13,17,19,23,73),(10,9,8,8,7,7,6,5)))
    types = {x[0] for x in cases}
    assert len(types)==12
    assert all((name,p,d) in cases for name in types for p,D in cutoffs.items() for d in range(1,D+1))
    data = {}
    for a in records("analysis_7to9.jsonl"):
        q = key(a),coeffs(a)
        if q in data:
            assert data[q]==a
        data[q] = a
    stats = Counter()
    compared = set()
    for k,row in cases.items():
        A = row["cells"]
        for c in row["classes"]:
            f = coeffs(c)
            a = data[k,f]
            compared.add((k,f))
            p = row["p"]
            x = roots(A,f,p)
            assert good_chart(f,p) and base_free(x,p)
            deg = degree(x,p)
            assert a["mu"]==deg
            assert not a["frobenius"] and deg in (1,2)
            stats["degree "+str(deg)] += 1
            if deg==1:
                assert len(echelon(x,p)[1])==a["span_rank"]
                result = deformation(A,x,p,a)
                stats["obstruction "+str(result)] += 1
    assert compared==data.keys()
    check_chart_bounds(cases,cutoffs,data)
    print("Census rows",len(cases),"class audit",dict(stats),flush=True)


if __name__=="__main__":
    main()
