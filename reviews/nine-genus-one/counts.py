"""Cubic leaves, RR thresholds, dimension totals and the surviving degrees."""
import json
from itertools import combinations, product
from pathlib import Path
from fractions import Fraction

from sympy import Matrix, diff, expand, factor, symbols


DATA = Path(__file__).resolve().parents[2] / "nine/genus-one/data"
cells = list(product((-1,0,1), repeat=2))


def cubic():
    a,p,u,v,L = symbols("a p u v L")
    M = a*p*(1-p**2)+u*(u**2-1)
    k = p**2*(u**2-1)/(u**2*(p**2-1))
    assert (diff(k,p)+a*diff(k,u)+2*p*M/(u**3*(p**2-1)**2)).cancel() == 0
    c = Matrix([u,-p,1])
    assert expand(Matrix([1,a,a*p-u]).dot(c.applyfunc(lambda q:q**3))-M) == 0
    lines = {tuple(x / next(z for z in x if z)) for x in
             map(Matrix, product((-1,0,1),repeat=3)) if not x.is_zero_matrix}
    assert len(lines) == 13
    # Off infinity, two cell lines can cross only at the following absolute
    # values of the last two coordinates (normalizing the first to one).
    affine = set()
    for (i,j),(i1,j1) in combinations(cells,2):
        x = Matrix([1,i,j]).cross(Matrix([1,i1,j1]))
        if x[0]:
            affine.add((abs(x[1]/x[0]),abs(x[2]/x[0])))
    assert affine == {(1,1),(1,2),(2,1),(1,0),(0,1)}
    for b, expected in [(1,3*v*(v-1)), (2,3*(v-1)*(v+1)**2)]:
        assert expand(b**2*v**3+(1-v)**3-b**2-expected) == 0
    assert 4*6+4*4+2 == 42 and 1+2**6*(42-4) == 2433
    print("Cubic: 13 lines, 42 odd places on each normalized sextic, genus 2433")


def lower(m,j,regular=True):
    # Smooth double cover: sum the m+1 Chern characters by Chern roots,
    # evaluating the sums of i^2 and i(m-i) before taking invariants.
    rr = Fraction(m+1, 12)*((2*m*m-2*m+1)*1152-(2*m*m+4*m-1)*768)
    rr += 64*(m+1)*(j*j-3*(m-1)*j)
    orb = (rr+64*((-1)**m)*(m+1))/2
    if not regular:
        return orb
    loss = sum((m-2*k+1)*(m+1)-max(m-3*k+1,0)*(m-k+1)
               for k in range(1,m//2+1))
    return orb-256*loss


def rr_thresholds():
    for j,M,O,val in ((0,47,7,8448),(1,63,10,20736),(2,79,12,35328)):
        for start,reg in ((M,True),(O,False)):
            assert all(lower(m,j,reg)<=0 for m in range(3+2*j//3,start))
            for h in range(start,start+6):
                row = [lower(h+6*k,j,reg) for k in range(4)]
                # The local sum splits at floor(m/3) and floor(m/2); hence
                # each residue class gives a cubic polynomial. Its Newton
                # coefficients about h are positive, proving the whole tail.
                while row:
                    assert row[0]>0
                    row=[b-a for a,b in zip(row,row[1:])]
        assert lower(M,j)==val
        print(f"RR twist -{j}h: regular from {M}, lower bound {val}, off nodes from {O}")


def scan_data():
    for m in range(1,9):
        for n in (0,-1,-2,6):
            file=DATA/f"scan_m{m}_n{n}_p524287.json"
            if not file.exists():
                continue
            rows=json.loads(file.read_text())
            if len(rows)==1 and rows[0]["T"]==[]:
                continue
            all_sets=set()
            counts={}
            for row in rows:
                T=row["T"]
                images={tuple(sorted((sg*i,sh*j) if not swap else (sg*j,sh*i) for i,j in T))
                        for sg,sh,swap in product((-1,1),(-1,1),(False,True))}
                assert len(images)==row["orbit_size"] and not all_sets.intersection(images)
                assert all(len(v)%2==n%2 for v in images)
                all_sets.update(images)
                for key,dim in dict(row["mu"], off=row["orb"]).items():
                    counts[key]=counts.get(key,0)+len(images)*dim
            assert len(all_sets)==256
            wanted={(3,0):1,(4,0):16,(5,0):12,(6,0):226,
                    (4,-1):1,(7,-1):1,(8,-1):69,(1,6):2016,(2,6):4560}
            assert counts["off"]==wanted.get((m,n),0)
            if (m,n)==(8,-1):
                assert [counts[str(k)] for k in (-3,-2,-1)]==[14,1,0]
            print(f"modular totals m={m}, twist={n}: {counts}")


def passes(a,b,c):
    # Sign of a t^2+b t+c on [0,1], with b<0, c>0 in this application.
    return a+b+c>=0 if 2*a<=-b else 4*a*c>=b*b


def survives(d,S,T8):
    # T8=8*S2: avoids rationals for both the continuous and integer cases.
    H=16*d*d+72*d
    return (passes(H-2*T8,-96*d,216) and passes(H-12*S,-96*d+24*S,72)
            and passes(H-2*T8,-96*d+8*S,136))


def survivors():
    pairs=[(d,S) for d in range(1,154) for S in range(3*d+1) if survives(d,S,S*S)]
    assert len(pairs)==2216
    region=[(d,S) for d,S in pairs if d>=6]
    assert len(region)==2167
    assert [(d,S) for d,S in region if 2*S<d]==[(6,2),(7,3)]
    # Verify an admissible integer profile for each degree, after imposing
    # both the cubic inequality and failure of the quartic's strict test.
    P=[(0,1,0),(0,0,1),(0,1,1),(0,1,-1),(1,1,0),(1,-1,0),(1,0,1),(1,0,-1)]
    incidence=[[k for k,(m,a,b) in enumerate(P) if m+i*a+j*b==0] for i,j in cells]
    witnessed=set()
    for d,S in region:
        if d in witnessed:
            continue
        q,r=divmod(S,8)
        if not survives(d,S,8*((8-r)*q*q+r*(q+1)**2)):
            continue
        for extra in combinations(range(8),r):
            v=[q+int(k in extra) for k in range(8)]
            if (sum(v[:2])<=sum(v[2:4]) and S+sum(v[4:])>=d
                and all(sum(v[k] for k in line)<=d for line in incidence)):
                witnessed.add(d)
                break
    assert witnessed==set(range(6,153))
    sample = [2,2,10,2,2,2,2,2]
    assert survives(20,sum(sample),8*sum(k*k for k in sample))
    assert max(sum(sample[k] for k in line) for line in incidence) <= 20
    print("2167 candidate pairs with d>=6; all 147 degrees retain integer profiles")


def verify_counts():
    cubic()
    rr_thresholds()
    scan_data()
    survivors()


if __name__=="__main__":
    verify_counts()
