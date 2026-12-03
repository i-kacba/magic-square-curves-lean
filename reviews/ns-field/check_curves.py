"""Audit self-intersections and field generators on the rational-plane census."""
from collections import Counter
from json import loads
from math import prod
from pathlib import Path

import sympy as sp

from check_characters import sc

t,u = sp.symbols("t u")


def load(path):
    return loads(Path(path).read_text())


def span(generators):
    group = {0}
    for v in generators:
        group |= {x^v for x in group}
    return group


def polynomial(f):
    return sp.Poly(f,t)


def branch_data(row):
    d = 1 if row["curve_type"]=="line" else 2
    forms = [polynomial(sp.sympify(s).subs(u,1)) for s in row["param"]]
    cells = [forms[0]+i*forms[1]+j*forms[2] for i,j in row["cells"]]
    places = {}
    for c,f in enumerate(cells):
        assert f
        fs = [(z.monic(),r) for z,r in f.factor_list()[1]]
        if f.degree()<d:
            fs.append((None,d-f.degree()))
        for z,r in fs:
            places.setdefault(z,{})[c] = r
    return d,cells,places


def parity_mask(orders):
    return sum(1<<c for c,e in orders.items() if e%2)


def lift_local(orders,H,all_bits):
    """Count paired branches on normalization via projective sign cosets."""
    data = sorted(orders.items(),key=lambda x:x[1])
    I = span([all_bits,parity_mask(orders)])
    branches = {min(x^i for i in I) for x in H}
    if len(data)==1:
        c,e = data[0]
        if e%2:
            return len(branches)*((e-1)//2),0
        mult = e//2
    elif len(data)==2:
        (_,a),(c,e) = data
        assert a==1
        mult = e
    elif len(data)==3:
        (_,a),(_,b),(c,e) = data
        assert a==b==1
        mult = e-1
    else:
        raise AssertionError(data)
    if mult==0:
        return 0,0
    bit = 1<<c
    assert bit not in I
    paired = sum(min(x^bit^i for i in I) in branches for x in branches)
    assert paired%2==0
    return mult*paired//2, mult*(len(branches)-paired)


def legendre_j(points):
    a,b,c,d = points
    v = (b-a)*(d-c)/((c-a)*(d-b))
    return sp.simplify(sp.cancel(256*(1-v+v*v)**3/(v*v*(1-v)**2)))


def compare_j(grouped):
    (a,b),(c,d) = grouped
    # Rationalize the first of the two independent double covers.
    q = (c-a)/(c-b)
    w = (d-a)/(d-b)
    I = 12*q*w+(q+w)**2
    J = -72*q*w*(q+w)+2*(q+w)**3
    return legendre_j([a,b,c,d]),sp.simplify(sp.cancel(6912*I**3/(4*I**3-J**2)))


def main():
    conf = load("surfaces/invariants/configurations.json")["configurations"]
    name_of = {frozenset(map(tuple,rep)):r["name"] for r in conf if r["k"]==7 for rep in r["orbit"]}
    source = load("exotic/second/data/negativity.json")["records"]
    computed = {(r["curve"],tuple(map(tuple,r["cells"]))):r for r in source}
    field = load("exotic/second/data/ns_field.json")["configurations"]
    rows = load("search/low-degree/census.json")["records"]
    census_fields = load("exotic/second/data/census_check.json")["configurations"]
    quadratic_fields = {name:set() for name in field}
    stats = Counter()
    j_witness = None
    for row in rows:
        if row["k"]!=7:
            continue
        name = name_of[frozenset(map(tuple,row["cells"]))]
        if row["curve_field"]!="Q":
            quadratic_fields[name].add(row["curve_field"])
            continue
        if row["curve_type"] not in ("line","conic"):
            continue
        d,cells,places = branch_data(row)
        all_bits = (1<<7)-1
        H = span([all_bits]+[parity_mask(e) for e in places.values()])
        r = len(H).bit_length()-2
        B = delta = other = n3 = 0
        for p,v in places.items():
            n = p.degree() if p is not None else 1
            if parity_mask(v):
                B += n
            local,cross = lift_local(v,H,all_bits)
            delta += n*local
            other += n*cross
            if len(v)==3:
                n3+=n
        degree = 2**r
        genus = 1-degree+sp.Rational(degree*B,4)
        KY = sp.Rational(degree*d,2)
        Y2 = 2*genus-2+2*delta-KY
        assert Y2 == degree*(d*d-n3)-other
        assert (r,B,genus)==(row["r"],row["B"],row["genus"])
        old = computed[row["equation"],tuple(map(tuple,row["cells"]))]
        assert (Y2,delta,KY)==(old["Y^2"],old["delta"],old["K.Y"])
        constants = set()
        for v in range(1<<7):
            if all((v&h).bit_count()%2==0 for h in H):
                constants.add(sc(prod(f.LC() for c,f in enumerate(cells) if (v>>c)&1)))
        generators = {1}
        for c in row["field_generators"]:
            generators |= {sc(z*c) for z in generators}
        assert constants == generators
        assert constants<=set(field[name]["square_class_group"])
        if Y2<0:
            assert Y2<=-4
        stats[name, bool(Y2<0)] += 1
        if Y2==0:
            print("Zero square",name,row["equation"],"classes",sorted(constants))
            for p,v in places.items():
                local,_ = lift_local(v,H,all_bits)
                if local:
                    print("delta contribution",p.as_expr(),local,
                          [(row["cells"][c],v[c]) for c in sorted(v)])
        if j_witness is None and r==2 and B==4 and genus==1:
            lists = {}
            for p,v in places.items():
                w = parity_mask(v)
                if w and p is not None:
                    mask = min(w,w^all_bits)
                    lists.setdefault(mask,[]).extend(sp.roots(p.as_expr(),t))
            if sorted(map(len,lists.values()))==[2,2]:
                double,actual = compare_j(list(lists.values()))
                if double!=actual:
                    j_witness = (name,row["equation"],row["cells"],list(lists.values()),double,actual)
    assert sum(stats.values())==91 and sum(n for (_,is_negative),n in stats.items() if is_negative)==90
    print("Census counts (type, negative):",sorted(stats.items()))
    for name,fields in quadratic_fields.items():
        assert fields == set(census_fields[name]["quadratic_fields"])
        for tag in fields:
            assert tag.startswith("Q(sqrt ") and tag.endswith(")")
            assert sc(int(tag[7:-1])) in field[name]["square_class_group"]
    print("Distinct j-invariants of intermediate and lift:",j_witness)
    assert j_witness is not None
    line_rows = load("surfaces/invariants/lines.json")["per_configuration"]
    for A,entries in line_rows.items():
        if A.startswith("7"):
            assert all(sp.Rational(row["C2"])<0 for row in entries if row["genus"]<=1)
            center = next(row for row in entries if row["line"]==[1,0,0])
            assert center["genus"]<=1 and sp.Rational(center["C2"])==-4
    small_lines = sum(row["genus"]<=1 for A,entries in line_rows.items()
                      for row in entries if A.startswith("7"))
    assert small_lines==104
    print("Checked line rows of genus at most one:",small_lines)


if __name__ == "__main__":
    main()
