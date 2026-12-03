"""Independent integer checks for the multiplicity constraints of Part 3."""

from itertools import combinations, product
from pathlib import Path
import sys

POINTS = [(0,1,0),(0,0,1),(0,1,-1),(0,1,1),
          (1,1,0),(1,-1,0),(1,0,1),(1,0,-1)]
CELLS = [(1,i,j) for i,j in product((-1,0,1), repeat=2)]
LINES = [tuple(k for k,P in enumerate(POINTS) if not sum(a*b for a,b in zip(L,P)))
         for L in CELLS+[(0,1,0),(0,0,1)]]


def nonnegative(A,B,C):
    return A+B+C >= 0 and not (A>0 and -2*A<B<0 and 4*A*C<B*B)


def miyaoka(d,S,S2times8):
    A = 8*d*d+36*d
    return (nonnegative(A-S2times8,-48*d,108)
            and nonnegative(A-6*S,-48*d+12*S,36)
            and nonnegative(A-S2times8,-48*d+4*S,68))


def admissible(d,v):
    A, B = sum(v[:2]), sum(v[2:4])
    O1, O2 = sum(v[4:6]), sum(v[6:])
    O = O1+O2
    if A>B or (B==0 and 2*O<d):
        return False
    b1,b2 = v[2]>A+O, v[3]>A+O
    if (b1 and b2) or (A+B+2*O<d and (b1 or b2 or abs(O1-O2)>B)):
        return False
    if O==0 and min(v[2:4])==0 and A+B<d:
        return False
    if any(sum(v[k] for k in L)>d for L in LINES):
        return False
    return miyaoka(d,A+B+O,8*sum(a*a for a in v))


def compositions(n):
    for bars in combinations(range(n+7), 7):
        endpoints = (-1,) + bars + (n+7,)
        yield tuple(b-a-1 for a,b in zip(endpoints,endpoints[1:]))


def normalize(P):
    scale = next(x for x in P if x)
    return tuple(x//scale for x in P)


def reps(vectors):
    maps = []
    for flip, sign, other in product((False,True),(-1,1),(-1,1)):
        out = []
        for m,s,d in POINTS:
            out.append(POINTS.index(normalize((m,sign*(d if flip else s),other*(s if flip else d)))))
        maps.append(out)
    return {min(tuple(v[k] for k in p) for p in maps) for v in vectors}


def source_reps(vectors):
    p = (0,1,3,2,5,4,7,6)
    q = (1,0,2,3,6,7,4,5)
    return {min(v, tuple(v[k] for k in p), tuple(v[k] for k in q),
                tuple(v[p[k]] for k in q)) for v in vectors}


def small():
    for d, S in [(6,2),(6,3),(7,3),(6,4),(7,4)]:
        vecs = [v for v in compositions(S) if admissible(d,v)]
        orbit_reps = reps(vecs)
        print((d,S), "labelled", len(vecs), "D4 classes", len(orbit_reps),
              "source classes", len(source_reps(vecs)), flush=True)
        if (d,S) in ((6,2),(7,3)):
            for v in sorted(orbit_reps):
                print("   ", v)


def min_squares(S, size):
    q, r = divmod(S,size)
    return (size-r)*q*q+r*(q+1)**2


def relaxed_exclusions(d,S):
    continuous = S*S if S<=2*d else 2*(d*d+(S-d)**2)
    integer = min_squares(S,8) if S<=2*d else min_squares(d,4)+min_squares(S-d,4)
    return (not miyaoka(d,S,8*min_squares(S,8)),
            2*S>5*d or not miyaoka(d,S,continuous),
            2*S>5*d or not miyaoka(d,S,8*integer))


def exact_witness(d,S):
    """Depth first search pruned by incidences and a sharp partial S2 bound."""
    m = []

    def rec(remaining, square):
        size = 8-len(m)
        if size == 0:
            return tuple(m) if remaining==0 and admissible(d,m) else None
        if not miyaoka(d,S,8*(square+min_squares(remaining,size))):
            return None
        index = len(m)
        bound = min(remaining, *(d-sum(m[k] for k in L if k<index)
                                for L in LINES if index in L))
        for value in range(max(0,remaining-d*(size-1)),bound+1):
            m.append(value)
            v = rec(remaining-value,square+value*value)
            m.pop()
            if v is not None:
                return v
        return None

    return rec(S,0)


def counts():
    # Use the source heuristic only as a candidate generator. Check every
    # returned witness against the independent arithmetic and incidence tests.
    root = Path(__file__).resolve().parents[2]
    sys.path.insert(0,str(root/"nine/genus-one/scripts"))
    from survivors3 import witness
    eligible, excluded_square, excluded_bezout, excluded_both = [], [], [], []
    alive, unknown = [], []
    for d in range(6,153):
        for S in range(3*d+1):
            if not miyaoka(d,S,S*S):
                continue
            eligible.append((d,S))
            integer0, continuous, integer1 = relaxed_exclusions(d,S)
            if integer0:
                excluded_square.append((d,S))
            if continuous:
                excluded_bezout.append((d,S))
            if integer1:
                excluded_both.append((d,S))
            if S <= 10:
                v = next((v for v in compositions(S) if admissible(d,v)),None)
            else:
                v = witness(d,S)
            if v is not None:
                assert sum(v)==S and admissible(d,v)
                alive.append((d,S,v))
            else:
                unknown.append((d,S))
    print("relaxed",len(eligible),"witnesses",len(alive),"degrees",len({d for d,_,_ in alive}))
    print("no heuristic witness",len(unknown),"integrality alone",len(excluded_square),
          "continuous Bezout",len(excluded_bezout),"integer centre bound",len(excluded_both))
    remaining = {(d,S): exact_witness(d,S) for d,S in sorted(set(unknown)-set(excluded_both))}
    for pair,v in remaining.items():
        print("exhaustive remaining case",*pair,v)
    extra = {pair for pair,v in remaining.items() if v is not None}
    assert extra == {(7,17),(15,32)}
    assert len(excluded_both) == 27 and len(remaining) == 4
    print("exact for the listed tests",len(alive)+len(extra),"pairs")
    print("witnesses with <=4 odd entries",sum(sum(a%2 for a in v)<=4 for d,S,v in alive))
    assert (len(eligible),len(alive),len(unknown),len({d for d,_,_ in alive}))==(2167,2136,31,147)


if __name__ == "__main__":
    small()
    if "--counts" in sys.argv:
        counts()
