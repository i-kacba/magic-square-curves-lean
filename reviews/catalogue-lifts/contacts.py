"""Plane-line intersections, tangent cones and a projective Jacobian length bound."""
from collections import defaultdict
from functools import reduce
from itertools import combinations
from math import comb, gcd
from flint import fmpz_poly, nmod_mat
from audit import CELLS


def point(coords):
    v=[n//reduce(gcd,coords) for n in coords]
    return tuple(v if next(t for t in v if t)>0 else [-t for t in v])


def cross(a,b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def restriction(F,cell):
    i,j = cell
    coeffs = [0]*(sum(next(iter(F)))+1)
    for (a,b,_),v in F.items():
        for h in range(a+1):
            coeffs[b+h]+=v*comb(a,h)*(-i)**h*(-j)**(a-h)
    return fmpz_poly(coeffs)


def local_form(F,P):
    pivot = next(i for i,t in enumerate(P) if t)
    a,b = sorted({0,1,2}-{pivot})
    # Direction variables perturb the last two free coordinates of the chosen representative.
    out = defaultdict(int)
    for ex,c in F.items():
        for i in range(ex[a]+1):
            for j in range(ex[b]+1):
                out[i,j] += c*P[pivot]**ex[pivot]*comb(ex[a],i)*P[a]**(ex[a]-i)*comb(ex[b],j)*P[b]**(ex[b]-j)
    n = min(i+j for (i,j),v in out.items() if v)
    return a,b,[out[i,n-i] for i in range(n+1)]


def jacobian_bound(F,local_length):
    # The singular scheme is contained in the intersection of two general
    # polars, of length <=(d-1)^2, and its Hilbert function is stable by
    # that degree. The unsaturated derivative ideal gives an upper bound.
    d = sum(next(iter(F)))
    t = (d-1)**2+1
    mon = [(i,j,t-i-j) for i in range(t+1) for j in range(t-i+1)]
    idx = {v:k for k,v in enumerate(mon)}
    rows=[]
    for a in range(3):
        for i in range(t-d+2):
            for j in range(t-d+2-i):
                v=[i,j,t-d+1-i-j]
                v[a]-=1
                row=[0]*len(mon)
                for e,c in F.items():
                    if e[a]:
                        row[idx[tuple(h+k for h,k in zip(e,v))]]=e[a]*c
                rows.append(row)
    for p in (65521,65519,65497):
        if len(mon)-nmod_mat(rows,p).rank()==local_length:
            return
    raise ValueError(f"unaccounted singular scheme, expected length {local_length}")


def branch_data(F,live):
    degree = sum(next(iter(F)))
    at=defaultdict(dict)
    places=[]
    for k,c in enumerate(CELLS):
        if not live>>k&1:
            continue
        r = restriction(F,c)
        for q,e in r.factor()[1]:
            if q.degree()==1:
                S,D=-int(q[0]),int(q[1])
                P=point((-c[0]*S-c[1]*D,S,D))
                at[P][k]=e
            elif e%2:
                # A nonrational intersection cannot belong to two cell lines.
                places.append((1<<k,q.degree()))
        if r.degree()<degree:
            at[point((-c[0],1,0))][k]=degree-r.degree()
    delta = length = 0
    ordinary_points=[]
    for P,orders in at.items():
        a,b,cone = local_form(F,P)
        n=len(cone)-1
        H=fmpz_poly(cone)
        ordinary=H.degree()>=n-1 and H.gcd(H.derivative()).degree()==0
        if n==1 or not ordinary:
            if n>1:
                assert n==2
                # A double tangent with plane intersection order three gives an A2 cusp.
                tangent = (H.factor()[1][0][0] if H.degree()==2 else None)
                u,v = (-int(tangent[0]),int(tangent[1])) if tangent is not None else (1,0)
                offset=[0]*3
                offset[a],offset[b]=u,v
                T=fmpz_poly([0,1])
                line=[v0+w*T for v0,w in zip(P,offset)]
                along=sum(c*line[0]**i*line[1]**j*line[2]**k for (i,j,k),c in F.items())
                assert along[3]!=0
                delta+=1
                length+=2
            places.append((sum(1<<k for k,e in orders.items() if e%2),1))
        else:
            assert n in (2,3)
            ordinary_points.append((P,n))
            delta+=n*(n-1)//2
            length+=(n-1)**2
            ordinary_support=sum(1<<k for k in orders)
            tangencies=0
            for k,e in orders.items():
                L=(1,*CELLS[k])
                u,v=L[b],-L[a]
                tangent = sum(c*u**i*v**(n-i) for i,c in enumerate(cone))==0
                if tangent:
                    assert e>n
                    tangencies+=1
                    odd=(e-(n-1))%2
                    places.append((ordinary_support if odd else ordinary_support^(1<<k),1))
                else:
                    assert e==n
            assert tangencies<=n
            places.append((ordinary_support,n-tangencies))
    jacobian_bound(F,length)
    if degree>=2 and delta>=degree-1:
        # A reducible quartic with total delta three has to be a line
        # and a cubic, with intersection number three. Three ordinary
        # nodes must then be collinear. At an ordinary triple point a line
        # and the remaining two transverse branches meet to order only two.
        assert degree==4 and delta==3
        if len(ordinary_points)==3:
            (p,_),(q,_),(r,_)=ordinary_points
            assert sum(a*b for a,b in zip(p,cross(q,r)))!=0
        else:
            assert len(ordinary_points)==1 and ordinary_points[0][1]==3
    return (degree-1)*(degree-2)//2-delta,[(v,d) for v,d in places if v and d]
