"""Recompute the curve relations and check exact point and family witnesses."""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod
from re import findall
from subprocess import run
from sys import argv

import sympy as sp

from check_twists import GRID, bits, cross, dot, evaluate, load, primitive, structures

t,u,m,S,D = sp.symbols("t u m S D")
BOARD = ((1,0),(-1,-1),(0,1),(-1,1),(0,0),(1,-1),(0,-1),(1,1),(-1,0))


def squareclass(q):
    p = int(sp.numer(q)*sp.denom(q))
    assert p
    return (-1 if p<0 else 1)*prod(k for k,e in sp.factorint(abs(p)).items() if e%2)


def formulas(cells):
    return tuple((1,*c) for c in cells)


def relations(cells, param):
    forms = [sp.Poly(l,t,u) for l in evaluate(formulas(cells),param)]
    assert all(f and f.is_homogeneous for f in forms)
    parity = {}
    for i,f in enumerate(forms):
        for g,e in f.factor_list()[1]:
            if e%2:
                pol = g.monic().as_expr()
                parity[pol] = parity.get(pol,0)^(1<<i)
    const = {}
    for k in range(128):
        if k.bit_count()%2==0 and all((v&k).bit_count()%2==0 for v in parity.values()):
            const[k]=squareclass(prod(forms[i].LC() for i in bits(k)))
    r = 7-len(const).bit_length()
    B = sum(sp.Poly(f,t,u).total_degree() for f,v in parity.items() if v not in (0,127))
    g = 1-2**r+sp.Rational(2**r*B,4)
    return const, B, r, g


def quotient_forms():
    cells = tuple(c for c in GRID if c not in ((1,-1),(1,1)))
    r = (t*t+u*u)**2
    h = 4*t*u*(t*t-u*u)
    q = 4*t*(t*t-u*u)
    return [(cells, (t*q,t*q+r,u*q),"quartic Gamma_A2"),
            (cells, (u*h,u*h-t*r,u*r),"quintic")]


def orbit(name_and_orbit, cells):
    return name_and_orbit[frozenset(cells)]


def descending(cells, kappa):
    out = []
    for fano in structures(formulas(cells)):
        W = {127^v for v in fano}|{0}
        intersection = set(kappa)&W
        if all(kappa[v]==1 for v in intersection):
            out.append((fano,len(intersection)==len(kappa)//8))
    return out


def check_curve_records(names):
    ledger = load("seven/campedelli/reconcile.json")
    census = load("search/low-degree/census.json")["records"]
    expected = {(e["equation"],tuple(map(tuple,e["A"]))):e
                for e in ledger if e["source"]=="census"}
    counts = Counter()
    exceptions = []
    partial = []
    explained = 0
    for row in census:
        if row["k"]!=7 or row["curve_field"]!="Q" or row["curve_type"] not in ("line","conic"):
            continue
        cells = tuple(map(tuple,row["cells"]))
        F = tuple(map(sp.sympify,row["param"]))
        const, B,r,g = relations(cells,F)
        name = orbit(names,cells)
        assert (r,B,g)==(row["r"],row["B"],row["genus"])
        ref = expected[row["equation"],cells]
        assert set(const.values())-{1}==set(ref["kappa_values"])
        indices = {c:1<<i for i,c in enumerate(cells)}
        for rel in row["relations"]:
            assert const[sum(indices[tuple(c)] for c in rel["cells"])]==squareclass(sp.Rational(rel["kappa"]))
        ds = descending(cells,const)
        Nfull = sum(full for _,full in ds)
        assert len(ds)==sum(d["Q_curve"] for d in ref["per_L"])
        assert Nfull==sum(d["Q_curve"] and d["full"] for d in ref["per_L"])
        if row["degenerate"]:
            continue
        counts["line/conic"]+=1
        if not ds:
            exceptions.append((name,row["equation"]))
        elif not Nfull:
            partial.append((name,row["equation"]))
        counts["line/conic descends"]+=bool(ds)
        counts["line/conic full"]+=bool(Nfull)
        if check_crossing_values(cells,F,const):
            explained += 1
    assert counts["line/conic"]==69 and counts["line/conic descends"]==67
    assert explained==51
    print("Nondegenerate curve records",dict(counts))
    print("Exceptions on lines and conics",exceptions)
    print("Only partial, first witness",len(partial),partial[:1])

    for cells,F,lab in quotient_forms():
        const,B,r,g = relations(cells,F)
        ds = descending(cells,const)
        assert (bool(ds),g)==((False,0) if lab=="quartic Gamma_A2" else (True,1))
        assert check_crossing_values(cells,F,const)
        print(lab,"class values",sorted(set(const.values())),"L",len(ds),
              "full",sum(flag for _,flag in ds))

    # Four independent identities give the complete relation group on Phi (refereed rank two).
    cells = tuple(c for c in GRID if c not in ((0,0),(1,0)))
    C = {c:m+c[0]*S+c[1]*D for c in cells}
    phi = (m*m+4*m*S-3*S*S-D*D)**2-8*S*S*((m-S)**2-D*D)
    X = m*m-D*D
    rels = [(tuple((i,j) for j in (-1,1)),v,a,b)
            for i,v,a,b in ((-1,2,-3,8),(0,3,-1,12),(1,6,5,24))]
    assert all(sp.expand((X+4*m*S+a*S*S)**2-b*S*S*prod(C[c] for c in T)-phi)==0
               for T,v,a,b in rels)
    U = ((-1,0),(-1,-1),(0,-1),(1,-1))
    h = D*D+4*(S-m)*D-S*S+3*m*m
    assert sp.expand(h*h-8*prod(C[c] for c in U)-phi)==0
    gen = [(sum(1<<cells.index(c) for c in T),v) for T,v,_,_ in rels]
    gen.append((sum(1<<cells.index(c) for c in U),2))
    const = {0:1}
    for a,v in gen:
        const |= {b^a:squareclass(w*v) for b,w in const.items()}
    assert len(const)==16
    ds = descending(cells,const)
    tw = load("seven/campedelli/twists.json")["7g"]
    L = tuple(map(tuple,tw["A"]))
    transform = next(f for f in board_actions() if {f(*c) for c in cells}==set(L))
    perm = [L.index(transform(*c)) for c in cells]
    candidates = []
    for tag,n,fail in tw["all_twists"]:
        d = tuple(map(int,findall(r"[+-]\d+",tag)))
        drep = [d[i] for i in perm]
        if all(squareclass(prod(drep[i] for i in bits(k)))==v for k,v in const.items()):
            candidates.append((tuple(squareclass(drep[0]*x) for x in drep),fail))
    print("Phi",len(ds),"full",sum(flag for _,flag in ds),sorted(set(candidates)))
    assert len(ds)==4 and all(flag for _,flag in ds)
    assert len(candidates)==2 and all("2" in fail.split() and "3" in fail.split() for _,fail in candidates)


def check_crossing_values(cells,F,kappa):
    polys = [sp.Poly(f,t,u) for f in evaluate(formulas(cells),F)]
    places = set()
    for a,b in combinations(polys,2):
        G = sp.gcd(a,b)
        for q,_ in G.factor_list()[1]:
            if q.total_degree()==1:
                f,g = q.coeff_monomial(t),q.coeff_monomial(u)
                places.add((-g,f))
    exc = False
    for a,b in places:
        values = [f.eval((a,b)) for f in polys]
        for mask,c in kappa.items():
            val = prod(values[i] for i in bits(mask))
            if val:
                assert squareclass(val)==c
                exc |= c!=1
    return exc


def board_actions():
    return [lambda x,y,a=a,b=b,s=s: (a*y,b*x) if s else (a*x,b*y)
            for a in (-1,1) for b in (-1,1) for s in (False,True)]


def board_values(P):
    return evaluate(formulas(BOARD),P)


def square(v):
    return v>=0 and isqrt(v)**2==v


def seven_distinct_square_values(board):
    values = set(board)-{0}
    return any(sum(square(v*w) for w in values)>=7 for v in values)


def trivial_box(binary,name,cells,record,old):
    a,b,c = formulas(record["triple"])
    dual = (cross(b,c),cross(c,a),cross(a,b))
    det = dot(a,dual[0])
    assert det
    M = [[det*dot(l,u) for u in dual] for l in formulas(cells)
         if l not in (a,b,c)]
    data = [record["N"],*(k for row in M for k in row)]
    result = run([binary],input=" ".join(map(str,data)),capture_output=True,check=True,text=True)
    points = set()
    for s in result.stdout.splitlines():
        roots = tuple(map(int,s.split()))
        if gcd(*roots)!=1:
            continue
        P = primitive(tuple(sum(roots[j]**2*dual[j][k] for j in range(3)) for k in range(3)))
        points.add(P)
    brds = {P:board_values(P) for P in points}
    assert all(P in old for P,B in brds.items() if seven_distinct_square_values(B)), "Unexpected seven-square board"
    out = {P for P,B in brds.items() if 0 not in B and len(set(B))==9}
    assert out<=old, "Unexpected seven-square board"
    assert len(out)==int(name=="7b")
    return len(points)


def check_points():
    points = load("seven/campedelli/search_N600.json")
    old_point = (180625,-41496,138600)
    old = {primitive((old_point[0],*f(*old_point[1:]))) for f in board_actions()}
    witnesses = {
        "7h": (98,71,50,25,73,121,96,75,48),
        "7c": (48672,72962,9409,4418,43681,82944,77953,14400,38690),
        "7d": (-7056,9839,12769,25009,5184,-14641,-2401,529,17424),
        "7g": (-22801,98,140450,202500,39249,-124002,-61952,78400,101299),
    }
    families = {
        ("7c",(1,1,1,-2,1,-2,-2)): ((3,1,1), (50,-99,-51), (t,u,-3*t-u)),
        ("7d",(1,-3,3,1,-1,-3,3)): ((2,1,0), (1,-2,26), (t,-2*t,u)),
        ("7d",(1,1,3,-3,3,-3,-1)): ((2,1,0), (1,-2,-26), (t,-2*t,u)),
    }
    hits = Counter()
    total = 0
    for name,row in points.items():
        cells = tuple(map(tuple,row["A"]))
        available = set()
        if len(argv)>1:
            n = trivial_box(argv[1],name,cells,row,old)
            assert n==next(c["n_points"] for c in row["twists"] if c["d"]==[1]*7)
            print(name,"trivial twist, exact projective points in box",n)
        for tw in row["twists"]:
            d = tuple(tw["d"])
            seen = set()
            nondeg = 0
            for rec in tw["points"]:
                P = tuple(rec["mSD"])
                brd = board_values(P)
                assert all(sum(brd[i] for i in line)==3*P[0] for line in
                           ((0,1,2),(3,4,5),(6,7,8),(0,3,6),(1,4,7),(2,5,8),(0,4,8),(2,4,6)))
                assert gcd(*P)==1 and P not in seen
                seen.add(P)
                A = evaluate(formulas(cells),P)
                assert all(x and square(x*d[i]*A[0]*d[0]) for i,x in enumerate(A))
                nondegenerate = 0 not in brd and len(set(brd))==9
                assert rec["nondegenerate"]==nondegenerate
                if seven_distinct_square_values(brd):
                    assert primitive(P) in old, "Unexpected seven-square board"
                if nondegenerate:
                    nondeg += 1
                    available.add(brd)
                total += 1
            if len(seen)==tw["n_points"]:
                assert nondeg == tw["n_nondegenerate"]
            if d==(1,)*7 and tw["n_nondegenerate"]:
                assert nondeg<=1 and tw["n_nondegenerate"]==1 and name=="7b"
                P = (180625,-41496,-138600)
                assert all(square(v) and v for v in evaluate(formulas(cells),P))
                assert len(set(board_values(P)))==9
            hits[name] += (nondeg>0 if d!=(1,)*7 else tw["n_nondegenerate"]>0)
            if (name,d) in families:
                coeff,witness,param = families.pop((name,d))
                assert witness in seen and sum(a*b for a,b in zip(witness,coeff))==0
                assert relations(cells,param)[1:]==(3,2,0)
        if name in witnesses:
            board = witnesses[name]
            assert board in available
            print(name,"board",board,"sum",sum(board[:3]))
            if name=="7d":
                assert sum(square(abs(v)) for v in board)==7
                assert isqrt(9839)==99 and isqrt(25009)==158
            if name=="7h":
                vals = evaluate(formulas(cells),(73,25,-23))
                d = (1,3,2,6,3,6,1)
                assert [3*v for v in vals]==[e*r*r for e,r in zip(d,(12,5,12,5,11,7,15))]
                a,b,c,e = 5,12,11,7
                assert b*b==6*(e*e-a*a) and c*c==4*e*e-3*a*a
                perm = [cells.index((j,i)) for i,j in cells]
                swapped = tuple(squareclass(d[perm[0]]*d[i]) for i in perm)
                assert swapped==(1,6,2,3,6,3,2)
                assert any(tuple(r["d"])==swapped and r["n_nondegenerate"]
                           for r in row["twists"])
    assert not families and sum(hits.values())==20
    print("Stored points checked",total,"twists with nondegenerate points",dict(hits))


def main():
    cfg = load("surfaces/invariants/configurations.json")["configurations"]
    names = {frozenset(map(tuple,s)):r["name"] for r in cfg if r["k"]==7 for s in r["orbit"]}
    check_curve_records(names)
    check_points()


if __name__=="__main__":
    main()
