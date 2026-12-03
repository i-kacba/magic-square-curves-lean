"""Audit character dimensions, configuration arithmetic and split-curve genera."""
from collections import Counter
from itertools import combinations, product
from json import loads
from math import comb
from pathlib import Path

from sage.all import QQ

from check_lattices import Curve, GRID, R, crossings, read

FORMS = [R.gen(0)+i*R.gen(1)+j*R.gen(2) for i,j in GRID]
M, S, D = R.gens()
QUADRATICS = (M*M, S*S, D*D, M*S, M*D, S*D)
DEGENERACY = FORMS + [S, D, S+D, S-D, S+2*D, S-2*D, 2*S+D, 2*S-D]
D4 = tuple(product((False, True), (-1, 1), (-1, 1)))


def conf_data():
    filename = Path("surfaces/invariants/configurations.json")
    return {r["name"]: tuple(sorted(GRID.index(tuple(c)) for c in r["cells"]))
            for r in loads(filename.read_text())["configurations"]}


def transform_cells(cells, swap, u, v):
    return tuple(sorted(GRID.index((u*j, v*i) if swap else (u*i, v*j))
                        for i,j in (GRID[a] for a in cells)))


def set_key(cells):
    return min(transform_cells(cells, *g) for g in D4)


def curve_key(f, cells):
    keys = []
    terms = QUADRATICS if f.total_degree() == 2 else R.gens()
    for swap, u, v in D4:
        image = f(M, v*D, u*S) if swap else f(M, u*S, v*D)
        coeffs = tuple(image.monomial_coefficient(m) for m in terms)
        scale = next(a for a in coeffs if a)
        keys.append((tuple(a/scale for a in coeffs), transform_cells(cells, swap, u, v)))
    return min(keys)


def accounting(config):
    sixes = {set_key(A): name for name, A in config.items() if len(A) == 6}
    ranks = {
        "6a": 20, "6b": 19, "6c": 20, "6d": 20, "6e": 18, "6f": 19, "6g": 18, "6h": 19,
        "6i": 19, "6j": 19, "6k": 20, "6l": 19, "6m": 19, "6n": 18, "6o": 20, "6p": 20,
    }
    source = read("picard_numbers")
    data = read("eigenspaces")
    for name, A in config.items():
        k = len(A)
        if k < 7:
            continue
        cross = crossings(A)
        triples = [B for B in cross.values() if len(B) == 3]
        doubles = [B for B in cross.values() if len(B) == 2]
        t = len(triples)
        dims = Counter({0: 1+t})
        nodes = Counter({0: t})
        octs = []
        recorded = {tuple(row['T']): row['dim'] for rows in data[name]['eigenspaces'].values() for row in rows}
        weighted_six = 0
        types = Counter()
        for size in range(2,k+1,2):
            for cells in combinations(A,size):
                T = set(cells)
                hit = [len(T & B) for B in triples]
                branched_exceptionals = [a for a in hit if a % 2]
                crossings_of_branch = sum(B <= T for B in doubles) + sum(branched_exceptionals)
                e_branch = 2*(size + len(branched_exceptionals)) - crossings_of_branch
                d = 3+t-e_branch
                assert d == 3-2*size+comb(size,2)+hit.count(0)-hit.count(3)
                assert recorded[cells] == d
                dims[size] += d
                nodes[size] += hit.count(0)
                if size == 6:
                    typ = sixes[set_key(T)]
                    types[typ] += 1
                    weighted_six += 22-ranks[typ]
                if size == 8:
                    octs.append(d)
        assert sum(nodes.values()) == t*2**(k-4)
        b2 = sum(dims.values())
        lo = b2-weighted_six-sum(octs)
        hi = b2-weighted_six-6*len(octs)
        assert (b2, weighted_six, [lo,hi]) == (
            source[name]["b2"], source[name]["transcendental_from_K3_pieces"], source[name]["rho_interval"])
        assert types == Counter(source[name]["six_line_pieces"])
        print(name, "types", sorted(types.items()), "dims", sorted(dims.items()),
              "nodes", sorted(nodes.items()), "octs", sorted(octs), "rho", lo, hi)


def genus(curve, cells):
    parts = []
    for a in cells:
        f = FORMS[a](*curve.phi)
        assert f
        odd = {q.monic() for q,e in f.factor() if e % 2}
        if (curve.e-f.degree()) % 2:
            odd.add(None)
        parts.append(frozenset(odd))
    span = {frozenset()}
    for part in parts[1:]:
        delta = part ^ parts[0]
        span |= {w ^ delta for w in span}
    rank = len(span).bit_length()-1
    b = sum(1 if q is None else q.degree() for q in set().union(*span))
    deg = 1 << rank
    g = 1-deg+QQ(deg*b)/4
    assert g.denominator() == 1
    return (int(g), 2**(len(cells)-1-rank))


def audit_genus(config):
    by_name = {}
    geometry = loads(Path("surfaces/invariants/lines.json").read_text())
    for name in sorted(config):
        A = config[name]
        for row in geometry["per_configuration"].get(name, []):
            f = sum(v*x for v,x in zip(row["line"],R.gens()))
            if row["degenerate_all_nine"]:
                continue
            key = curve_key(f, A)
            value = (row["genus"], row["components"])
            by_name[key] = value
    conic_index = {}
    census = loads(Path("search/low-degree/census_conics.json").read_text())
    for row in census["records"]:
        f = R(row["curve"]["equation"].split("=")[0])
        cells = tuple(GRID.index(tuple(c)) for c in row["cells"])
        conic_index[curve_key(f,cells)] = (row["genus"], row["components"])
    source = read("split_curves")
    counts = Counter()
    missing = {}
    observed = {}
    for roman, table in source.items():
        A = table["cells"]
        cross = crossings(A)
        for record in table["curves"]:
            curve = Curve(record, A, cross)
            if any(curve.f % f == 0 for f in DEGENERACY):
                continue
            for extra in [()] + [(b,) for b in range(9) if b not in A]:
                cells = (*A, *extra)
                g, n = genus(curve, cells)
                counts[curve.e, len(cells), g] += 1
                key = curve_key(curve.f, cells)
                if curve.e == 1:
                    assert by_name[key] == (g,n), (roman, curve.eq, extra, g,n)
                elif g <= 1:
                    if key not in conic_index:
                        missing[key] = (roman, curve.eq, extra, g, n)
                    else:
                        assert conic_index[key] == (g,n), (roman, curve.eq, extra, g,n)
                if curve.eq in ("2*m - S", "2*m - D", "3*m - S - D",
                                "m^2 - 2*m*S - 2*S^2 - m*D - 2*S*D"):
                    observed[roman, curve.eq, extra] = (g,n)
    print("nondegenerate genus histogram (degree, cells, genus)", sorted(counts.items()))
    print("missing conic-census rows of genus <= 1 (one witness per orbit)", list(missing.values()))
    print("named examples", sorted(observed.items()))


if __name__ == "__main__":
    config = conf_data()
    accounting(config)
    audit_genus(config)
