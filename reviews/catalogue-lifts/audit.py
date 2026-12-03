"""Independent geometric ranks and component fields, with modular witnesses and exact resultants."""
from functools import lru_cache
from itertools import product, combinations
import json
from pathlib import Path
import math
import re
import sys
import sympy as sp
import numpy as np
from flint import fmpz_mpoly_ctx

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "search/catalogue-lifts"
CELLS = list(product(range(-1, 2), repeat=2))
BOARD = [7, 0, 5, 2, 4, 6, 3, 8, 1]
VARS = sp.symbols("m S D")
R = fmpz_mpoly_ctx.get(("m","s","z"))
m, s, z = R.gens()


def load(file):
    return json.loads(file.read_text())


def terms(eq):
    expr = sp.sympify(eq.replace("^","**"),locals={str(x):x for x in VARS})
    return {e:int(c) for e,c in sp.Poly(expr,*VARS).clear_denoms()[1].primitive()[1].terms()}


def mask(board):
    return sum(1 << c for c,a in zip(BOARD,board.replace("/","")) if a=="X")


def dot(i,j):
    return (i&j).bit_count()%2


def basis(items):
    pivots = {}
    for orig in items:
        v = orig
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
            yield orig


@lru_cache(maxsize=None)
def squareclass(x):
    return (-1 if x<0 else 1)*math.prod(p for p,e in sp.factorint(abs(x)).items() if e%2)


def span(values):
    out = {1}
    for v in values:
        out |= {squareclass(t*v) for t in out}
    return out


def ordinal(i,j,mode):
    a,b,w = mode
    return (a*j,b*i) if w else (a*i,b*j)


MODES = list(product((-1,1),(-1,1),(False,True)))


def image(poly, mode):
    a,b,w = mode
    return {(i,k,j) if w else (i,j,k):v*a**j*b**k for (i,j,k),v in poly.items()}


def key(poly):
    t = sorted(poly.items())
    return tuple((e,sp.Rational(v,t[0][1])) for e,v in t)


def grid(bits,mode):
    return sum(1<<CELLS.index(ordinal(i,j,mode)) for k,(i,j) in enumerate(CELLS) if bits>>k&1)


def relative_signs(F, live, primes):
    # A smooth F_p point lifts to Q_p by Hensel. A regular unit which is a
    # constant times a square has constant quadratic character on these points.
    differences = []
    anchors = {}
    for p in primes:
        nonres = np.array([int(pow(x,(p-1)//2,p)==p-1) for x in range(p)])
        x,y = np.indices((p,p),dtype=np.int64)
        xx,yy = [np.ones_like(x)],[np.ones_like(y)]
        for _ in range(sum(next(iter(F)))):
            xx.append(xx[-1]*x%p)
            yy.append(yy[-1]*y%p)
        def val(dx,dy):
            return sum((c%p)*(i if dx else 1)*(j if dy else 1)*xx[i-dx]*yy[j-dy]
                       for (i,j,_),c in F.items() if i>=dx and j>=dy)%p
        smooth = (val(0,0)==0)&((val(1,0)!=0)|(val(0,1)!=0))
        signs = np.zeros_like(x)
        for k,(i,j) in enumerate(CELLS):
            if live>>k&1:
                f = (x+i*y+j)%p
                smooth &= f!=0
                signs += nonres[f]<<k
        vals = sorted(set(map(int,signs[smooth])))
        if vals:
            anchors[p] = vals[0]
            differences.extend(v^vals[0] for v in vals[1:])
    return list(basis(differences)), anchors


def certify_square(F, f, constant):
    # In Q(x)[y]/F, z=h*y+sqrt(f/constant) has this norm polynomial.
    # A squarefree norm of degree 2 deg_y F is a primitive-element
    # presentation. Two deg_y F factors prove the quadratic algebra splits.
    v = 0 if F.degrees()[0]>0 else 1
    y = (m,s)[v]
    degree = F.degrees()[v]
    for h in (1,2,-1,3):
        norm = F.resultant(constant*(z-h*y)**2-f, v)
        factors = [(q.degrees()[2],e) for q,e in norm.factor()[1] if q.degrees()[2]>0]
        if all(e==1 for _,e in factors):
            assert sum(d for d,_ in factors)==2*degree,(factors,degree)
            return sorted(d for d,_ in factors)==[degree,degree]
    raise ValueError("no primitive element in the tried shifts")


def relations(C, recs):
    F = terms(C["equation"])
    poly = R.from_dict({(i,j,0):a for (i,j,_),a in F.items()})
    cells = [m+i*s+j for i,j in CELLS]
    live = sum(1<<k for k,f in enumerate(cells) if f%poly)
    diff,anchors = relative_signs(F,live,(17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103))
    possible = [a for a in range(1,512) if not a&~live and a.bit_count()%2==0 and not any(dot(a,b) for b in diff)]
    candidates = span(recs[0].get("constants",[]))
    result = {0:1}
    for a in basis(possible):
        constants = [c for c in candidates if all(c%p==0 or dot(a,b)==int(pow(c%p,(p-1)//2,p)==p-1)
                                                   for p,b in anchors.items())]
        f = math.prod(cells[k] for k in range(9) if a>>k&1)
        good = next((c for c in constants if certify_square(poly,f,c)),None)
        assert good is not None,(C["id"],a,constants)
        result.update({a^b:squareclass(good*c) for b,c in result.items()})
    assert set(result)=={0,*possible}
    return live,result


def main():
    from contacts import branch_data
    curves = load(DATA/"curves_data.json")["curves"]
    records = load(DATA/"lifts.json")["records"]
    count = 0
    for C in curves:
        name=C["id"]
        if name not in records or (sys.argv[1:] and name not in sys.argv[1:]):
            continue
        recs = records[name]
        assert len({mask(r["mask"]) for r in recs})==len(recs)==130
        live,classes = relations(C,recs)
        g,places = branch_data(terms(C["equation"]),live)
        assert g==C["g_B"]
        for rec in recs:
            A = mask(rec["mask"])&live
            rel = [c for b,c in classes.items() if b&~A==0]
            k = A.bit_count()-len(rel).bit_length()
            assert 2**(A.bit_count()-1-k)==len(rel)==rec["components"]
            supports = [(v&A,d) for v,d in places if v&A not in (0,A)]
            b = sum(d for _,d in supports)
            pivot = A&-A
            kd = len(list(basis((v^A if v&pivot else v) for v,_ in supports)))
            field = set(rel)
            radicals=list(map(int,re.findall(r"sqrt\((-?\d+)\)",rec["field"])))
            assert span(rec.get("constants",[]))==field==span(radicals)
            data = (k,kd,b,(4+2**k*(4*g-4+b))//4,k+len(field).bit_length()-1)
            assert data==tuple(rec[t] for t in ("k","k_div","b","genus","k_Q")),(name,rec,data)
            count += 1
        print(name,g,len(classes),len(recs),"checked",flush=True)
    print("verified records:",count)

if __name__=="__main__":
    main()
