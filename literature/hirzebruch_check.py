# Check Hirzebruch's Chern number formula (as quoted in Suciu, arXiv:math/0010105v2, Thm 6.3)
# on the 3x3-grid line arrangement and its sub-arrangements, exponent N = 2.
from itertools import combinations
from fractions import Fraction
cells=[(i,j) for i in (-1,0,1) for j in (-1,0,1)]
gridlines=[l for l in combinations(cells,3) if (l[1][0]-l[0][0])*(l[2][1]-l[0][1])==(l[2][0]-l[0][0])*(l[1][1]-l[0][1])]
assert len(gridlines)==8
def D4(c):
    i,j=c; return [(i,j),(-j,i),(-i,-j),(j,-i),(i,-j),(-i,j),(j,i),(-j,-i)]
def canon(S):
    imgs=[frozenset(D4(c)[g] for c in S) for g in range(8)]
    return min(tuple(sorted(x)) for x in imgs)
def invariants(S):
    S=set(S); n=len(S)
    triples=[l for l in gridlines if set(l)<=S]
    pairs_in_triples={frozenset(p) for l in triples for p in combinations(l,2)}
    m2=sum(1 for p in combinations(sorted(S),2) if frozenset(p) not in pairs_in_triples)
    m3=len(triples); s=m2+m3; b2=m2+2*m3
    return n,s,m2,m3,b2
def chern(n,s,m2,b2,N=2):
    c1=((3*b2-s-5*n+9)*N**2-4*(b2-n)*N+(b2+n+m2))*Fraction(N)**(n-3)
    c2=((b2-2*n+3)*N**2-2*(b2-n)*N+(b2+s-m2))*Fraction(N)**(n-3)
    return c1,c2
# braid arrangement sanity check from Suciu: n=6,s=7,m2=3,b2=11 -> (0,24)
print('braid',chern(6,7,3,11))
for k in (6,7,8,9):
    orbits={}
    for S in combinations(cells,k):
        orbits.setdefault(canon(S),S)
    print('k=%d: %d D4-orbits'%(k,len(orbits)))
    for key,S in sorted(orbits.items()):
        n,s,m2,m3,b2=invariants(S); c1,c2=chern(n,s,m2,b2)
        nodes=m3*2**(k-4)
        released=sorted(set(cells)-set(S))
        print('  released',released,'triple pts',m3,'double pts',m2,'nodes',nodes,'c1^2',c1,'c2',c2, 'CI check (n-5)^2 2^(n-2), (n^2-7n+16)2^(n-3) with n=k-1:',(k-6)**2*2**(k-3),((k-1)**2-7*(k-1)+16)*2**(k-4))
