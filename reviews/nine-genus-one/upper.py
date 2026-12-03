"""Independent upper ranks for the cubic and twisted quartic, via flag coordinates."""
import json
from functools import lru_cache

from flint import fmpz_mpoly_ctx, nmod_mat

from forms import CELLS, DATA

PRIME = 65521
R = fmpz_mpoly_ctx.get(("f","v","s"))
f,v,s = R.gens()


def triples(d):
    return [(i,j,d-i-j) for i in range(d+1) for j in range(d+1-i)]


@lru_cache(maxsize=None)
def blocks(a,m,cell):
    i,j = cell
    # x·c=0, x=(-i*s-j-f,s,1), c=(1,i+v,j+f-s*v), with v=df/ds.
    # A different standard monomial basis from that in the source.
    mons = [(A,B) for A in triples(a) for B in triples(m) if not(A[2] and B[2])]
    X0=[(-i*s-j-f)**k for k in range(a+1)]
    X1=[s**k for k in range(a+1)]
    C1=[(i+v)**k for k in range(m+1)]
    C2=[(j+f-s*v)**k for k in range(m+1)]
    rows={}
    for col,(A,B) in enumerate(mons):
        image=X0[A[0]]*X1[A[1]]*C1[B[1]]*C2[B[2]]
        for key,c in image.terms():
            uf,uv,_ = key
            if 2*uf+uv < m:
                if key not in rows:
                    rows[key]=[0]*len(mons)
                rows[key][col]=int(c)%PRIME
    return len(mons), rows


def check(m,n):
    stored=json.loads((DATA/f"scan_m{m}_n{n}_p524287.json").read_text())
    total=0
    for record in stored:
        T=set(map(tuple,record["T"]))
        e={c:(m+int(c in T))//2 for c in CELLS}
        a=sum(e.values())+(n-len(T))//2-2*m
        nullity=0
        if a>=0:
            constraints=[]
            for c in CELLS:
                nc, rows=blocks(a,m,c)
                bound=2*e[c]-int(c in T)
                constraints.extend(row for (uf,uv,_),row in rows.items() if 2*uf+uv<bound)
            nullity=nc-nmod_mat(constraints,PRIME).rank() if constraints else nc
        assert nullity==record["orb"],(m,n,T,nullity,record["orb"])
        total+=record["orbit_size"]*nullity
    print(f"independent exact ranks modulo {PRIME}: m={m}, twist={n}, total {total}",flush=True)
    blocks.cache_clear()


if __name__=="__main__":
    for m,n in [(3,0),(4,-1),(4,0),(5,0),(5,-2)]:
        check(m,n)
