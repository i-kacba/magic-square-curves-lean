"""Sage Python. Binary forms on a rational normalization, including the p=1 conics over Q(zeta_3)."""
from collections import Counter
import itertools
import json
from pathlib import Path
from sage.all import QQ, PolynomialRing, NumberField, prod

ROOT=Path(__file__).resolve().parents[2]
cells=list(itertools.product((-1,0,1),repeat=2))
board=(7,0,5,2,4,6,3,8,1)


def analyse(coords,K):
    m,S,D=coords
    fs=[m+i*S+j*D for i,j in cells]
    d=max(f.degree() for f in fs if f)
    masks={}
    coeff=[]
    for k,f in enumerate(fs):
        fac=f.factor()
        coeff.append(f.leading_coefficient())
        for q,e in fac:
            if e%2:
                masks[q.monic()]=masks.get(q.monic(),0)|(1<<k)
        if (d-f.degree())%2:
            masks[None]=masks.get(None,0)|(1<<k)
    out={}
    for n in (6,7,8,9):
        for active in itertools.combinations(range(9),n):
            A=sum(1<<k for k in active)
            b=sum(q.degree() if q is not None else 1 for q,v in masks.items() if v&A not in (0,A))
            E=[e for e in range(512) if not e&~A and not e.bit_count()%2
               and not any((e&v).bit_count()%2 for v in masks.values())]
            constants=[prod((coeff[k] for k in active if e>>k&1),K(1)) for e in E]
            rank=n-len(E).bit_length()
            g=(4+2**rank*(b-4))//4
            out[A]=(rank,b,g,constants)
    return out


def main():
    Dbase=ROOT/"search/catalogue-lifts"
    recs=json.loads((Dbase/"lifts.json").read_text())["records"]
    eq={c["id"]:c["equation"] for c in json.loads((Dbase/"curves_data.json").read_text())["curves"]}
    T=PolynomialRing(QQ,"t")
    t=T.gen()
    U=(t*t+1)**2
    V=4*t*(t*t-1)
    profiles={"012":(U,t*V-U,V),"021":(t*V,U-t*V,V),"102":(U+t*V,t*V-U,2*V)}
    S3=PolynomialRing(QQ,"m,S,D")
    for prof,coords in profiles.items():
        name="profile-"+prof
        assert S3(eq[name])(*coords)==0
        # The parameter is (m+S)/D for 012 and 102 and m/D for 021.
        mm,ss,dd=coords
        assert (mm if prof=="021" else mm+ss)==t*dd
        rows=analyse(coords,QQ)
        seven=[]
        for rec in recs[name]:
            a=sum(1<<k for k,ch in zip(board,rec["mask"].replace("/","")) if ch=="X")
            k,b,g,constants=rows[a]
            assert (k,b,g)==tuple(rec[v] for v in ("k","b","genus"))
            assert all(v.is_square() for v in constants)
            if a.bit_count()==7 and g==7:
                seven.append((rec["mask"],rec["config"]))
        assert [min(r[2] for a,r in rows.items() if a.bit_count()==n) for n in (7,8,9)]==[7,29,89]
        print(prof,sorted(seven),flush=True)

    K=NumberField(t*t+t+1,"w")
    w=K.gen()
    TK=PolynomialRing(K,"s")
    s=TK.gen()
    mm,ss,dd=s*s+w,s*s-2*s-w,-s*s-2*w*s+w
    assert dd*dd+w*ss*ss+w*w*mm*mm==0 and dd-mm==s*(ss-mm)
    rows=analyse((mm,ss,dd),K)
    seen=set()
    counts=Counter()
    for a,(k,b,g,C) in rows.items():
        if a.bit_count()<7:
            continue
        if a==511^(1<<4):
            assert (k,b,g)==(3,4,1)
            assert all(q.is_square() or (-q).is_square() for q in C) and any(not q.is_square() for q in C)
        # Stabilizer of this conic fixes the axes up to signs; swapping axes exchanges its conjugates.
        orbit=min(sum(1<<cells.index((u*i,v*j)) for h,(i,j) in enumerate(cells) if a>>h&1)
                  for u,v in itertools.product((-1,1),repeat=2))
        if orbit not in seen:
            counts[a.bit_count(),g]+=1
            seen.add(orbit)
    print("p=1, geometric curve/set orbits modulo board symmetries",sorted(counts.items()))


if __name__=="__main__":
    main()
