"""Audit the conic genera, reflection axes and Segre-number arithmetic."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from json import loads
from math import gcd
from pathlib import Path

ROOT = Path("surfaces/invariants")
GRID = list(product((-1,0,1), repeat=2))
D4 = list(product((False,True),(-1,1),(-1,1)))


def read(name):
    return loads((ROOT/(name+".json")).read_text())


def primitive(v):
    v = tuple(v)
    n = gcd(*v)
    if not n:
        return v
    if next(x for x in v if x) < 0:
        n = -n
    return tuple(x//n for x in v)


def dot(a,b):
    return sum(u*v for u,v in zip(a,b))


def cross(a,b):
    return tuple(a[j]*b[k]-a[k]*b[j] for j,k in ((1,2),(2,0),(0,1)))


def matrix_product(a,b):
    return tuple(tuple(dot(row,col) for col in zip(*b)) for row in a)


def matrix_vector(a,b):
    return tuple(dot(row,b) for row in a)


def adjugate(rows):
    a,b,c = rows
    return tuple(zip(cross(b,c),cross(c,a),cross(a,b)))


def frame(points):
    a,b,c,d = points
    replacements = (dot(d,cross(b,c)),dot(d,cross(c,a)),dot(d,cross(a,b)))
    if not all(replacements) or not dot(a,cross(b,c)):
        return None
    cols = [tuple(u*v for u in row) for row,v in zip((a,b,c),replacements)]
    return tuple(zip(*cols))


def projective_involutions(A):
    forms = {(1,i,j) for i,j in A}
    origin = next(value for pts in combinations(sorted(forms),4) if (value:=frame(pts)))
    origin_inv = adjugate(origin)
    found = {}
    for pts in permutations(sorted(forms),4):
        target = frame(pts)
        if target is None:
            continue
        M = matrix_product(target,origin_inv)
        MM = matrix_product(M,M)
        if any(MM[i][j] for i in range(3) for j in range(3) if i!=j):
            continue
        if len({MM[i][i] for i in range(3)}) != 1:
            continue
        action = {v:primitive(matrix_vector(M,v)) for v in forms}
        if set(action.values()) != forms or all(w == v for v,w in action.items()):
            continue
        N = tuple(zip(*adjugate(M)))
        eig = sum(N[i][i] for i in range(3))
        difference = tuple(tuple(N[i][j]-(eig if i==j else 0) for j in range(3)) for i in range(3))
        axis = primitive(next(row for row in difference if any(row)))
        centre = primitive(next(col for col in zip(*difference) if any(col)))
        fixed = {primitive(cross(axis,v)) for v in forms if v != axis}
        n = len(fixed)
        is_branch = axis in forms
        genus = 1 + (2**(n-2)*(n-4))//2
        moved = tuple(sorted((v[1:],w[1:]) for v,w in action.items() if v != w))
        found[moved] = (axis,centre,n,is_branch,genus,2**(len(A)-n-is_branch))
    return found


def audit_involutions(config):
    for name,rows in read("involutions").items():
        A = [tuple(v) for v in config[name]["cells"]]
        found = projective_involutions(A)
        expected = {}
        for record in rows:
            key = tuple(sorted((tuple(v),tuple(w)) for v,w in record["swapped_cells"]))
            expected[key] = (tuple(record["fixed_line"]),tuple(record["centre"]),record["n"],
                             record["branch"],record["genus_over_line"],record["components_over_line"])
        assert found == expected, (name, found, expected)
        print(name,"arrangement involutions",len(found))


def conic_key(matrix,cells):
    cells = tuple(cells)
    variants = []
    for swap,a,b in D4:
        indices = (0,2,1) if swap else (0,1,2)
        signs = (1,b,a) if swap else (1,a,b)
        pulled_back = primitive(matrix[3*indices[i]+indices[j]]*signs[i]*signs[j]
                                for i in range(3) for j in range(3))
        transformed = (tuple(sorted((a*j,b*i) if swap else (a*i,b*j) for i,j in cells)))
        variants.append((pulled_back,transformed))
    return min(variants)


def squarefree(a):
    s = -1 if a<0 else 1
    a = abs(a)
    for p in range(2,a+1):
        while a % (p*p) == 0:
            a //= p*p
    return s*a


def audit_conics(config):
    census = loads(Path("search/low-degree/census_conics.json").read_text())
    known = {}
    for row in census["records"]:
        key = conic_key(row["curve"]["matrix"],map(tuple,row["cells"]))
        known[key] = (row["genus"],row["components"],row["r"],row["B"],row["field_generators"])
    source = read("conic_test")
    for e in (-1,1):
        name = "Q-" if e < 0 else "Q+"
        # B=u²+euv+v² and V=(0,u,v).
        # The second intersection of the line through (2:1:e) in direction V is
        # B*(2,1,e)-3*(u+e*v)*V.
        tangent = {}
        for i,j in GRID:
            a,b,c = 2-2*i+e*j, 2*e-2*e*i-2*j, 2+i-2*e*j
            if b*b == 4*a*c:
                tangent[i,j] = squarefree(a or c)
        assert len(tangent) == 6 and set(tangent.values()) == {1,3}
        original_cls = source[name]["alpha_classes"]
        assert {k:-v for k,v in original_cls.items()} == {str(list(k)):v for k,v in tangent.items()}
        other = [k for k in GRID if k not in tangent]
        assert other == [(-1,e),(0,0),(1,-e)]  # concurrent nontangent lines
        centre = (0,1,e)
        assert 3*centre[0]**2 != 4*(centre[1]**2+e*centre[1]*centre[2]+centre[2]**2)
        M = (3,0,0,0,-4,-2*e,0,-2*e,-4)
        for label,row in source[name]["configs"].items():
            A = [tuple(v) for v in config[label]["cells"]]
            r = sum(c in other for c in A)
            branch = 2*r
            genus = 1-2**r+2**r*branch//4
            components = 2**(len(A)-1-r)
            assert set(tangent[c] for c in A if c in tangent) == {1,3}
            assert row["obstructing_ratio_classes"] == [3]
            assert (genus,components,r,branch) == tuple(row[k] for k in ("genus","components","rank","branch_points"))
            key = conic_key(M,A)
            if genus <= 1:
                assert known[key] == (genus,components,r,branch,[3]), (label,name,known.get(key))
            print(name,label,"genus",genus,"components",components)


def segre_checks(config):
    inv = {r["name"]:r for r in read("invariants")}
    for label,row in config.items():
        k = row["k"]
        if k<7:
            continue
        K2,c2 = inv[label]["K2"],inv[label]["c2"]
        nodes = 2**(k-4)*row["t3"]
        s = K2-c2+Q(3,2)*nodes
        local = Q(11,18)*nodes
        assert (s>local) == (k==9)
        print(label,"orbifold Segre",s,"threshold",local)
    hbar = {}
    for r in (2,4):
        lower = Q(2,r+1)
        full = Q(r,2)-1+Q(1,2*r)
        reg = Q(r+1,3)-1-(Q(r+1,3)*lower**3-lower**2)
        diff = 2-Q(1,r)+Q((r-2)**2,r)
        hbar[r] = full-reg
        print("scalar order",r,"hbar0",hbar[r],"h1",diff/6-hbar[r])
    assert hbar == {2:Q(11,108),4:Q(81,200)}
    assert Q(4,27)*40+Q(4,75)*23 < Q(64,6)
    assert Q(16,6)-24*hbar[2]-16*hbar[4] < 0
    assert (-768+11*69)<0<(-768+11*70)
    print("BTVA margin at r=70",Q(-768+11*70,108))


if __name__ == "__main__":
    cfg = {r["name"]:r for r in read("configurations")["configurations"]}
    audit_conics(cfg)
    audit_involutions(cfg)
    segre_checks(cfg)
