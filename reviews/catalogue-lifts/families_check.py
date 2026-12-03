"""Discriminants, reducible members, conjugate pencils, and bounds for the omitted profiles."""
from ast import parse, literal_eval, Assign, Name
from itertools import combinations
from functools import reduce
from audit import DATA, ROOT, CELLS, basis, relative_signs, terms, load
import sympy as sp


def families():
    m,s,d,p=sp.symbols("m S D p")
    M,T,Z=sp.symbols("M T Z")
    side=(M-T)*(M-Z)
    corner=(M+T-Z)**2-4*M*T
    product=sp.prod(m+i*s+j*d for i,j in CELLS if (i,j)!=(0,0))
    sub={M:m*m,T:s*s,Z:d*d}
    assert sp.expand((side*corner).subs(sub)-product)==0
    tree=parse((DATA/"families.py").read_text())
    family=next(literal_eval(a.value) for a in tree.body if isinstance(a,Assign)
                and isinstance(a.targets[0],Name) and a.targets[0].id=="FAMILIES")
    for label,formula in sorted(family.items()):
        F=sp.sympify(formula.replace("^","**"),locals={str(x):x for x in (m,s,d,p)})
        coeff={e:v for e,v in sp.Poly(F,m,s,d).terms()}
        assert all(not(i%2 or j%2 or k%2) for i,j,k in coeff)
        G=sum(v*M**(i//2)*T**(j//2)*Z**(k//2) for (i,j,k),v in coeff.items())
        Q2,Q1,Q0=sp.Poly(G,p).all_coeffs()
        a=label.endswith("113276")
        h=p*(p-2) if a else p*(5*p-2)
        us=(p-1)*M+(p-3)*T+(p+1)*Z if a else (5*p-1)*M+(1-3*p)*(T+Z)
        uc=M+(3-2*p)*T+(2*p-1)*Z if a else M+(2*p-1)*(T+Z)
        assert sp.expand(4*h*side+G-us**2)==0
        corner_identity=3*h*corner+G-uc**2 if a else h*corner-G+uc**2
        assert sp.expand(corner_identity)==0
        assert sp.expand(Q1**2-4*Q2*Q0-(48 if a else -16)*side*corner)==0
        # The map to Sym²(P¹), recording the unordered roots, is dominant.
        polys=(Q1/Q2,Q0/Q2)
        J=sp.Matrix([[sp.diff(f,v).subs({M:1,T:4,Z:9}) for v in (T,Z)] for f in polys]).det()
        assert J!=0
        # A smooth coefficient conic pulls back under coordinate squaring.
        # Its six coordinate intersections govern the signs and singularities.
        H=sp.hessian(G,(M,T,Z))/2
        print(label,"Jacobian",J,"conic det",sp.factor(H.det()),
              "vertices",list(map(sp.factor,H.diagonal())),
              "side discriminants",[sp.factor(H.extract(ij,ij).det()) for ij in combinations(range(3),2)])
        print("p=1",sp.factor(G.subs(p,1)))
        # A smooth member of the conic family in squared coordinates is
        # pulled back along the square map. At these special parameters
        # the conic passes through exactly one coordinate vertex.
        exceptional=3*p*p-6*p-1 if a else 5*p*p-2*p+1
        assert sp.rem(H[0,0],exceptional,p)==0
        assert all(sp.gcd(item,exceptional)==1 for item in
                   [H[1,1],H[2,2],H.det(),*(H.extract(ij,ij).det() for ij in combinations(range(3),2))])
        assert sp.gcd(G.subs({M:0,T:1,Z:1}),exceptional)==1
        # No branch at the node (1:0:0) for any kept cell. Each other
        # noncentral intersection is even by the binary-square restriction.
        for i,j in CELLS:
            if i or j:
                pol=sp.Poly(F.subs(m,-i*s-j*d),s,d,p)
                assert all(not e%2 for q,e in pol.factor_list()[1] if q.degree(s)+q.degree(d)>0)
                coef=sp.Poly(pol.as_expr(),s,d).coeffs()
                assert sp.Poly(sp.gcd_list(coef),p).degree()==0 and max(sp.degree(c,p) for c in coef)==2
        witnesses=[]
        for prime in (17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
            root=next((x for x in range(prime) if int(exceptional.subs(p,x))%prime==0),None)
            if root is not None:
                local={e:int(v.subs(p,root))%prime for e,v in coeff.items()}
                witnesses.extend(relative_signs(local,511,(prime,))[0])
        ranks=list(basis(witnesses))
        def rank(A):
            c0=A&-A
            return len(list(basis((v^A if v&c0 else v)&A for v in ranks)))
        assert rank(511^16)==4 and rank(511)==5
        for size in (7,8):
            for cs in combinations(range(9),size):
                A=sum(1<<j for j in cs)
                b=4 if A&16 else 0
                assert 1+2**rank(A)*(1+b//4)>=17
        print("irrational members: 8c rank 4; all seven/eight-cell genera at least 17")


def omitted():
    genus={"121":3,"112":4,"122":9,"212":9,"123":16,"132":16,"213":16}
    for c in load(ROOT/"prior/heights/curves.json")["curves"]:
        prof=c["id"].removeprefix("profile-")
        if prof not in genus:
            continue
        F=terms(c["equation"])
        if prof=="121":
            x,y=sp.symbols("x y")
            delta=(-x**8+8*x**6-10*x**4-16*x**2+3)/(4*(x*x-1)**2)
            affine=sum(v*y**j*x**k for (_,j,k),v in F.items())
            assert sp.rem(affine,y*y-delta,y).cancel()==0
            # At x=1,-1 and infinity there are two unramified points
            # apiece on this hyperelliptic model. Record the odd valuations
            # of 1+i*y+j*x there, where y has poles of orders 1,1,2.
            vv=[sum(1<<k for k,(i,j) in enumerate(CELLS) if i or 1+j*a==0) for a in (1,-1)]
            vv.append(sum(1<<k for k,(i,j) in enumerate(CELLS) if i==0 and j!=0))
            for ij in combinations(range(9),7):
                A=sum(1<<k for k in ij)
                assert sum(2 for v in vv if v&A not in (0,A))>=4
        diffs,_=relative_signs(F,511,(23,29,31,37,41,43,47,53,59,61,67,71,73,79))
        bounds=[]
        for n in (7,8,9):
            ranks=[]
            for cells in combinations(range(9),n):
                A=sum(1<<j for j in cells)
                ranks.append(len(list(basis((r^A if r>>cells[0]&1 else r)&A for r in diffs))))
            k=min(ranks)
            bounds.append((n,k,1+2**k*(genus[prof]-1)))
        print(prof,"(cell count, rank >=, genus >=)",bounds)
        assert bounds[0][2]>7


if __name__=="__main__":
    families()
    omitted()
