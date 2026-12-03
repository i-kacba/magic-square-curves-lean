"""Verify the Campedelli twist lists using exact sign cones and local class sets."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from json import loads
from math import gcd, isqrt
from pathlib import Path
from sys import argv

GRID = tuple(product(range(-1, 2), repeat=2))
FORMS = tuple((1, *c) for c in GRID)
FULL = 127
CLASS = (1, -1, 2, -2, 3, -3, 6, -6)


def load(name):
    return loads(Path(name).read_text())


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    return tuple(u[j]*v[k]-u[k]*v[j] for j, k in ((1,2), (2,0), (0,1)))


def primitive(v):
    g = gcd(*v)
    if next(x for x in v if x) < 0:
        g = -g
    return tuple(x//g for x in v)


def bits(v):
    return [i for i in range(7) if v >> i & 1]


def evaluate(L, P):
    return tuple(dot(l, P) for l in L)


def crossings(L):
    ps = {primitive(cross(a,b)) for a,b in combinations(L,2)}
    return {P:sum(1<<i for i,a in enumerate(evaluate(L,P)) if a==0) for P in ps}


@lru_cache(None)
def structures(L):
    forbidden = set(v for v in crossings(L).values() if v.bit_count()==3)
    triples = [(a,b,c, (1<<a)|(1<<b)|(1<<c)) for a,b,c in combinations(range(7),3)]
    all_fano = {frozenset(v for a,b,c,v in triples if s[a]^s[b]^s[c]==0)
                for s in permutations(range(1,8))}
    return {f for f in all_fano if f.isdisjoint(forbidden)}


def twist_counts(fano):
    tw = Counter()
    for L in fano:
        H = [0]+[v if v&1==0 else v^FULL for v in L]
        for a,b,c in product(H, repeat=3):
            tw[tuple(CLASS[((a>>i)&1)|(((b>>i)&1)<<1)|(((c>>i)&1)<<2)]
                     for i in range(7))] += 1
    return tw


def mod_diagonal(v):
    return v ^ FULL if v&1 else v


def sign_vector(values):
    return mod_diagonal(sum(1<<i for i,x in enumerate(values) if x<0))


def real_patterns(L):
    """Solve each strict sign cone by examining vertices after scaling to l_i >= 1."""
    out = set()
    for mask in range(0,128,2):
        signed = tuple(tuple((-1 if i in bits(mask) else 1)*x for x in f)
                       for i,f in enumerate(L))
        for a,b,c in combinations(signed,3):
            det = dot(a,cross(b,c))
            if not det:
                continue
            vec = tuple(x+y+z for x,y,z in zip(cross(a,b),cross(b,c),cross(c,a)))
            if det<0:
                vec = tuple(-x for x in vec)
            if min(evaluate(signed,vec))>=abs(det):
                out.add(mask)
                break
    return out


def valuation(n,p):
    if n==0:
        return 10**6
    k = 0
    while n%p==0:
        n//=p
        k+=1
    return k


def local_class(n,p):
    v = valuation(n,p)
    unit = n//p**v
    if p==2:
        return (int(unit%8 in (5,7)) | (int(unit%8 in (3,5))<<1) | ((v%2)<<2))
    return (unit%3-1) | ((v%2)<<1)


def local_vector(d,p):
    return tuple(local_class(n,p)^local_class(d[0],p) for n in d)


@lru_cache(None)
def soluble_conic(coefs,p):
    """A primitive zero modulo p^k lifts by the strong form of Hensel."""
    representatives = (1,-1,3,-3,2,-2,6,-6) if p==2 else (1,-1,3,-3)
    modulus = 32 if p==2 else 27
    diag = [representatives[c] for c in coefs]
    residues = [{(a*x*x % modulus, x%p!=0) for x in range(modulus)} for a in diag]
    third = {z for z,_ in residues[2]}
    third_primitive = {z for z,primitive in residues[2] if primitive}
    return any((-x-y)%modulus in (third if u or v else third_primitive)
               for (x,u),(y,v) in product(*residues[:2]))


def padic_patterns(L,p):
    """Partition Z_p patches until valuations stabilize or the perturbation is central."""
    out = set()
    P0 = crossings(L)
    for k in range(3):
        directions = [i for i in range(3) if i!=k]
        patch_cross = {tuple(P[i]*pow(P[k],-1,p**14) % p**14 for i in directions): vals
                       for P,vals in P0.items() if P[k]%p and all(P[i]%p==0 for i in range(k))}
        digits = [range(p) if i>k else (0,) for i in directions]
        stack = [(x,y,p) for x,y in product(*digits)]
        while stack:
            x,y,M = stack.pop()
            P = [1]*3
            P[directions[0]],P[directions[1]] = x,y
            vals = evaluate(L,P)
            stable = [None]*7
            close = 0
            needs_refinement = False
            for i,(l,v) in enumerate(zip(L,vals)):
                a,b = [l[j] for j in directions]
                scale = gcd(a,b,M)
                if a==b==0:
                    stable[i] = local_class(v,p)
                elif v%(M*scale)==0:
                    close |= 1<<i
                elif (M*scale)//gcd(v,M*scale) >= (8 if p==2 else p):
                    stable[i] = local_class(v,p)
                else:
                    needs_refinement = True
            z = bits(close)
            if len(z)>1 and not needs_refinement:
                needs_refinement = not any(zero==close and (u-x)%M==(v-y)%M==0
                                           for (u,v),zero in patch_cross.items())
            if needs_refinement:
                assert M<p**14, (L,p,k,x,y,M,close,vals,patch_cross)
                stack.extend((x+a*M,y+b*M,p*M) for a,b in product(range(p),repeat=2))
                continue
            assert len(z)<=3
            if len(z)==3:
                assert L[z[0]][0]==L[z[1]][0]==L[z[2]][0]==1
                q = next(q for q in (0,1,2) if len({L[i][q] for i in z})==3)
                z.sort(key=lambda i:L[i][q])
            for c in product(range(8 if p==2 else 4),repeat=len(z)):
                if len(z)==3:
                    # The midpoint satisfies 2*l_mid-l_first-l_last=0.
                    a,b,d = c
                    diag = (a^local_class(-1,p), b^local_class(2,p), d^local_class(-1,p))
                    if not soluble_conic(diag,p):
                        continue
                values = list(stable)
                for i,v in zip(z,c):
                    values[i]=v
                out.add(tuple(v^values[0] for v in values))
    return out


def primes_to(n):
    return [p for p in range(5,n+1) if all(p%d for d in range(2,isqrt(p)+1))]


def unit_patterns(L,p,required):
    squares = {i*i%p for i in range(1,p)}
    remaining = set(required)
    for k in range(3):
        for tail in product(range(p),repeat=2-k):
            P = (0,)*k+(1,)+tail
            vals = [v%p for v in evaluate(L,P)]
            fixed = sum(1<<i for i,v in enumerate(vals) if v and v not in squares)
            z = [1<<i for i,v in enumerate(vals) if v==0]
            free = {0}
            for v in z:
                free |= {a|v for a in free}
            remaining.difference_update(mod_diagonal(fixed|a) for a in free)
            if not remaining:
                return remaining
    return remaining


def good_at_3(L,H):
    allowed = {0}
    for v in H:
        a,b,c = (L[i] for i in bits(v))
        if abs(dot(a,cross(b,c)))==3:
            allowed.add(mod_diagonal(v))
    return allowed


def audit_points(L,fano,bound):
    """Compute square classes, completing the missing coordinates at branch points."""
    nmax = 3*bound
    ps = primes_to(nmax) + [2,3]
    classes = {1:0}
    for n in range(2,nmax+1):
        p = next(p for p in ps if n%p==0)
        classes[n] = classes[n//p] ^ (1<<(ps.index(p)+1))
    classes.update({-n:v^1 for n,v in list(classes.items())})
    @lru_cache(None)
    def restriction(H,zero):
        return {v&~zero:v for v in [0,*H,*(v^FULL for v in H),FULL]}

    odd_allowed = {H:good_at_3(L,H) for H in fano}
    hits = Counter()
    for P in product(range(-bound,bound+1),repeat=3):
        if gcd(*P)!=1 or next(x for x in P if x)<0:
            continue
        values = evaluate(L,P)
        zero = sum(1<<i for i,v in enumerate(values) if not v)
        actual = [classes[v] if v else None for v in values]
        coeff = {p:sum(1<<i for i,x in enumerate(actual) if x is not None and x>>j&1)
                 for j,p in enumerate([-1]+ps)}
        coeff = {p:v for p,v in coeff.items() if v}
        for H in fano:
            classes_here = restriction(H,zero)
            assert len(classes_here)==16
            if not all(v in classes_here for v in coeff.values()):
                continue
            assert not any(p>=5 for p in coeff)
            assert mod_diagonal(classes_here[coeff.get(3,0)]) in odd_allowed[H]
            hits[zero.bit_count()] += 1
    return hits


def main():
    cases = load("seven/campedelli/twists.json")
    conf = load("surfaces/invariants/configurations.json")["configurations"]
    orbits = [frozenset(map(tuple,c["cells"])) for c in conf if c["k"]==7]
    assert {frozenset(map(tuple,v["A"])) for v in cases.values()} == set(orbits)
    total = 0
    for name,row in sorted(cases.items()):
        L = tuple((1,*c) for c in row["A"])
        fano = structures(L)
        stash = crossings(L)
        assert all(len(H)==7 for H in fano)
        stab = []
        index = {tuple(c):i for i,c in enumerate(row["A"])}
        for a,b,flip in product((-1,1),(-1,1),(False,True)):
            image = [(a*j,b*i) if flip else (a*i,b*j) for i,j in row["A"]]
            if set(image)==index.keys():
                stab.append([index[x] for x in image])
        representatives = {min(tuple(sorted(sum(1<<g[i] for i in bits(v)) for v in H))
                               for g in stab) for H in fano}
        print(name, "Fano", len(fano), "orbits", len(representatives))
        maximal = max(fano,key=lambda H:len(good_at_3(L,H)))
        broken = sorted(good_at_3(L,maximal)-{0})
        if len(broken)>1:
            print("  a Fano structure with two broken diagonals",sorted(maximal),
                  [bits(v if v.bit_count()==3 else v^127) for v in broken])
        assert len(fano)==row["n_structures"]
        assert len(representatives)==dict(zip(sorted(cases), (3,14,7,8,17,4,8,10)))[name]
        for P,v in stash.items():
            nonzero = [x for x in evaluate(L,P) if x]
            assert any(a*b<0 or isqrt(a*b)**2!=a*b for a,b in combinations(nonzero,2))
        total += len(stash)
        tw = twist_counts(fano)
        reference = {"".join(f"{e:+d}" for e in d): n for d,n in tw.items()}
        assert reference=={s:n for s,n,_ in row["all_twists"]}
        if len(argv)>1 and name not in argv[1:]:
            continue
        loc = {p:padic_patterns(L,p) for p in (2,3)}
        real = real_patterns(L)
        assert len(real) == 22-sum(v.bit_count()==3 for v in stash.values())
        odd = {}
        for p in primes_to(343):
            squares = {i*i%p for i in range(1,p)}
            pats = {d:int(d%p not in squares) for d in CLASS}
            required = {d:sum(pats[e]<<i for i,e in enumerate(d)) for d in tw}
            # A scalar sign on all seven entries is quotiented out. The first entry is 1.
            failed = unit_patterns(L,p,set(required.values()))
            for d,pattern in required.items():
                if pattern in failed:
                    odd.setdefault(d,p)
        expected = {}
        for d in tw:
            fail = ([] if sign_vector(d) in real else ["inf"])
            fail += [str(p) for p in (2,3) if local_vector(d,p) not in loc[p]]
            if d in odd:
                fail.append(f"p{odd[d]}")
            expected["".join(f"{e:+d}" for e in d)] = " ".join(fail)
        assert expected=={s:fail for s,_,fail in row["all_twists"]}
        print("  local",len(real),*[len(loc[p]) for p in (2,3)],
              "globally locally soluble",sum(not f for f in expected.values()),
              "highest first obstruction",max(odd.values(),default=None))
        print("  height 25 twist checks",dict(audit_points(L,fano,25)))
    assert total==114 # Sum of 21-2t over the eight seven-cell configurations.


if __name__=="__main__":
    main()
