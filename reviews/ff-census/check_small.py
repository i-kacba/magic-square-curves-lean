"""Direct finite-field enumeration by tables of squares, without factorization."""
from functools import lru_cache
from itertools import combinations, product
from json import loads
from pathlib import Path

from flint import nmod_poly

GRID = tuple(product(range(-1,2),repeat=2))


def records(name):
    return [loads(s) for s in Path("search/ff-census/data",name).read_text().splitlines()]


def point(v,p):
    h = next((x%p for x in v if x%p),None)
    if h is None:
        return None
    return tuple(x*pow(h,-1,p)%p for x in v)


def mix(terms,p):
    return tuple(sum(a*x for (a,_),x in zip(terms,row))%p
                 for row in zip(*(f for _,f in terms)))


def conv(a,b,p):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return tuple(v%p for v in out)


def bform_power(a,b,d,p):
    r = (1,)
    for _ in range(d):
        r = conv(r,(b,a),p)
    return r


@lru_cache(None)
def source_matrices(p,d):
    return tuple(matrix((a,b,c,e),d,p)
                 for a,b,c,e in product(range(p),repeat=4)
                 if ((c==0 and e==1) or c==1) and (a*e-b*c)%p)


def matrix(abce,d,p):
    a,b,c,e = abce
    return tuple(conv(bform_power(a,b,k,p),bform_power(c,e,d-k,p),p)
                 for k in range(d+1))


def transform(f,M,p):
    return tuple(sum(x*y for x,y in zip(f,row))%p for row in zip(*M))


def board_group(A):
    return [(e,f,h) for e,f,h in product((-1,1),(-1,1),(False,True))
            if {(e*j,f*i) if h else (e*i,f*j) for i,j in A}==set(A)]


def boards(msd,A,p):
    m,S,D = msd
    for a,b,swap in board_group(A):
        U,V = (D,S) if swap else (S,D)
        yield m,tuple(a*x%p for x in U),tuple(b*x%p for x in V)


def square_normalize(msd,p):
    c = next(x for f in msd for x in f if x)
    nonsq = next(i for i in range(2,p) if pow(i,(p-1)//2,p)!=1)
    a = pow(c,-1,p)*(1 if pow(c,(p-1)//2,p)==1 else nonsq)%p
    return tuple(tuple(a*x%p for x in f) for f in msd)


def canonical(msd,A,p):
    return min(square_normalize(q,p) for M in source_matrices(p,len(msd[0])-1)
               for q in boards(tuple(transform(f,M,p) for f in msd),A,p))


def eval_hom(f,P,p):
    s,t = P
    d = len(f)-1
    return sum(a*pow(s,i,p)*pow(t,d-i,p) for i,a in enumerate(f))%p


def equivalent(model,reported,A,p):
    """Match three source values, then check the candidate substitutions exactly."""
    D = len(model[0])-1
    assert len(reported[0])==D+1
    pts = [(1,0),*((t,1) for t in range(p))]
    def value(sub,x):
        return point(tuple(eval_hom(f,x,p) for f in sub),p)
    targets = [value(reported,x) for x in ((1,0),(0,1),(1,1))]
    for data in boards(model,A,p):
        vals = [(x,value(data,x)) for x in pts]
        preimages = [[x for x,v in vals if v==goal] for goal in targets]
        for a,b,c in product(*preimages):
            if len({a,b,c})<3:
                continue
            k = (c[0]*b[1]-c[1]*b[0])%p
            h = (a[0]*c[1]-a[1]*c[0])%p
            sub = matrix((k*a[0],h*b[0],k*a[1],h*b[1]),D,p)
            if square_normalize(tuple(transform(f,sub,p) for f in data),p)==square_normalize(reported,p):
                return True
    return False


def cross(a,b):
    return tuple(a[j]*b[k]-a[k]*b[j] for j,k in ((1,2),(2,0),(0,1)))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def determinant(A):
    a,b,c = [(1,*u) for u in A]
    return dot(a,cross(b,c))


def solve_coordinates(marked,values,p):
    a,b,c = [(1,*u) for u in marked]
    inv = pow(dot(a,cross(b,c))%p,-1,p)
    dual = (cross(b,c),cross(c,a),cross(a,b))
    return tuple(mix([(inv*v[k],f) for v,f in zip(dual,values)],p) for k in range(3))


def good_chart(msd,p):
    return len({point(mix(list(zip((1,*c),msd)),p),p) for c in GRID}|{None})==10


def base_free(root,p):
    if not any(f[-1] for f in root):
        return False
    h = nmod_poly([],p)
    for f in root:
        h = h.gcd(nmod_poly(list(f),p))
    return h.degree()==0


def anchors(p,d):
    remaining = {point(v,p) for v in product(range(p),repeat=d+1) if any(v)}
    while remaining:
        a = min(remaining)
        yield a
        remaining.difference_update(point(transform(a,M,p),p) for M in source_matrices(p,d))


def enumerate_small(A,p,d,keep_degenerate=False,anchor=None):
    squares = {conv(x,x,p): x for x in product(range(p),repeat=d+1)
               if keep_degenerate or any(x)}
    triples = [T for T in combinations(A,3) if determinant(T)==0]
    if anchor is None:
        anchor = max(A,key=lambda c:sum(c in T for T in triples))
    through = [T for T in triples if anchor in T]
    i,j = next((i,j) for i,j in combinations([c for c in A if c!=anchor],2)
               if determinant((anchor,i,j)))
    mates = {}
    if len(through)>=2:
        i,j = [next(c for c in T if c!=anchor) for T in through[:2]]
        for v,T in zip((i,j),through):
            mate = next(c for c in T if c not in (v,anchor))
            k = 0 if v[0]!=anchor[0] else 1
            lam = (mate[k]-anchor[k])*pow((v[k]-anchor[k])%p,-1,p)%p
            mates[v] = (lam,1-lam)
    marked = (anchor,i,j)
    out = set()
    for a in anchors(p,d):
        y = conv(a,a,p)
        S0,S1 = [[f for f in squares
                  if v not in mates or mix(((mates[v][0],f),(mates[v][1],y)),p) in squares]
                 for v in marked[1:]]
        for b,c in product(S0,S1):
            msd = solve_coordinates(marked,(y,b,c),p)
            vals = [mix(list(zip((1,*a),msd)),p) for a in A]
            if not all(x in squares for x in vals):
                continue
            if not keep_degenerate and not good_chart(msd,p):
                continue
            if not base_free([squares[x] for x in vals],p):
                continue
            out.add(canonical(msd,A,p))
    return out


def main():
    for rec in records("census_7to9.jsonl"):
        A = tuple(map(tuple,rec["cells"]))
        p,d,k = rec["p"],rec["d"],rec["name"]
        if not (k in ("7f","7h") and p in (5,7,11) and d<=3):
            continue
        found = enumerate_small(A,p,d)
        expected = {tuple(tuple(c[key]) for key in ("m","S","D")) for c in rec["classes"]}
        assert found==expected, (k,p,d,len(found),len(expected))
        print(k,p,d,len(found),flush=True)
    six = records("census_6.jsonl")
    for rec in six:
        if rec["name"]=="6p" and rec["d"]==1:
            p = rec["p"]
            found = enumerate_small(tuple(map(tuple,rec["cells"])),p,1)
            assert len(found)==len(rec["classes"])
            print("6p",p,1,len(found),flush=True)
    for p in (5,7,11,13):
        found = enumerate_small(GRID,p,2,keep_degenerate=True,anchor=(0,0))
        assert len(found)==1
        m,S,D = found.pop()
        assert any(m) and (not any(S) or not any(D))
        print("9a",p,2,"one class with nonzero centre",flush=True)


if __name__=="__main__":
    main()
