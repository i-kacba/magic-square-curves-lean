"""Audit pair counts and join the two censuses by the simultaneous orbit of equation and cells."""
from collections import Counter
from functools import lru_cache
from audit import CELLS, MODES, DATA, ROOT, grid, image, key, load, mask, span, terms
from contacts import restriction


def action_on_pair(F,A,g):
    # F(m,g v); accompanying labels move by the transpose of g.
    a,b,w=g
    return key(image(F,g)),grid(A,(b,a,w) if w else g)


def val(r):
    return r["b"],r["k"],r["genus"],span(r.get("constants",[]))


def main():
    cc=load(DATA/"curves_data.json")["curves"]
    records=load(DATA/"lifts.json")["records"]
    config={sum(1<<CELLS.index(tuple(c)) for c in A):row["name"]
            for row in load(ROOT/"surfaces/invariants/configurations.json")["configurations"] for A in row["orbit"]}
    hits,near,near_deg,c9=Counter(),Counter(),Counter(),Counter()
    lookup={}
    sevens={}
    for c in cc:
        name=c["id"]
        if name not in records:
            continue
        F=terms(c["equation"])
        stab=[g for g in MODES if key(image(F,g))==key(F)]
        degenerate=c["degree"]==1 and (not F.get((1,0,0)) or c["vanishing_cells"])
        seen=set()
        records_by_size=records[name]
        for r in records_by_size:
            A=mask(r["mask"])
            assert r["config"]==config.get(A,"9a" if A==511 else None)
            for g in MODES if c["degree"]<=2 else ():
                pair=action_on_pair(F,A,g)
                if pair in lookup:
                    assert val(lookup[pair])==val(r)
                lookup[pair]=r
            orbit=min(grid(A,g) for g in stab)
            if orbit in seen:
                continue
            seen.add(orbit)
            n=A.bit_count()
            if n>=7 and r["genus"]<=1:
                hits[bool(degenerate),n]+=1
                assert degenerate or r.get("constants")
            if n==7 and 2<=r["genus"]<=5:
                (near_deg if degenerate else near)[r["genus"]]+=1
                assert degenerate or r.get("constants")
            if n==7 and not degenerate and r["field"]=="Q":
                sevens.setdefault(r["genus"],set()).add((name,r["config"]))
        if c["degree"]==4 and name.startswith("omit") and len(c["nonsquare_cells"])==1:
            bit=1<<CELLS.index(tuple(c["nonsquare_cells"][0]))
            minima=[min(r["genus"] for r in records_by_size if not mask(r["mask"])&bit
                        and r["mask"].count("X")==n) for n in (8,7)]
            c9[(c["g_B"],*minima)]+=1
    assert sum(hits.values())==127 and sum(v for (d,_),v in hits.items() if not d)==75
    assert near=={3:46,5:193} and sum(c9.values())==61
    assert sorted(sevens)[:3]==[7,17,25]
    print("hits (degenerate?, number of cells)",dict(hits))
    print("near misses, nondegenerate / degenerate",dict(near),dict(near_deg))
    print("genus 7",sorted(sevens[7]))
    print("C9 (base genus, eight-cell genus, seven-cell minimum)",sorted(c9.items()))

    # Use the consolidated census itself; store the actual simultaneous orbit keys.
    records=load(ROOT/"search/low-degree/census.json")["records"]
    count=Counter()
    unique=set()
    for r in records:
        typ=r["curve_type"]
        if typ!="line" and not (typ=="conic" and r["curve_field"]=="Q" and r["k"]>=7):
            continue
        F=terms(r["equation"].split("=")[0])
        A=sum(1<<CELLS.index(tuple(c)) for c in r["cells"])
        assert mask(r["mask"])==A
        pair=(key(F),A)
        assert val(lookup[pair])==(r["B"],r["r"],r["genus"],span(r["field_generators"]))
        canonical=min(action_on_pair(F,A,g) for g in MODES)
        assert canonical not in unique
        unique.add(canonical)
        count[typ]+=1
    assert count=={"line":328,"conic":38}
    print("distinct matching simultaneous orbits from census.json",dict(count))

    bad=[]
    allsq=0
    source=load(ROOT/"prior/heights/curves.json")["curves"]
    checks=load(DATA/"omitted_cell_check.json")
    by_id={q["id"]:q for q in checks}
    for c in source:
        if c["id"] not in by_id:
            continue
        F=terms(c["equation"])
        deg=sum(next(iter(F)))
        actual=[]
        for cell in CELLS:
            f=restriction(F,cell)
            if f and ((deg-f.degree())%2 or any(e%2 for _,e in f.factor()[1])):
                actual.append(list(cell))
        assert actual==by_id[c["id"]]["nonsquare_cells"]
        if not actual:
            allsq+=1
        elif actual!=[c["omitted_cell"]]:
            bad.append((c["id"],c["omitted_cell"],actual))
    assert len(by_id)==76 and len(bad)==38
    print("omission mismatches, all-square entries",len(bad),allsq,"examples",bad[:5])


if __name__=="__main__":
    main()
