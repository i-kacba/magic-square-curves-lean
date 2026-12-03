"""Enumerate character subspaces via RREF and check stored cover data."""
from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
from json import loads
from math import gcd
from operator import or_, xor
from pathlib import Path

GRID = tuple(product(range(-1, 2), repeat=2))
FORMS = tuple((1, i, j) for i, j in GRID)
ORDER = ("rational", "K3", "Enriques", "K3 (non-minimal)", "Enriques (non-minimal)",
         "properly elliptic", "general type")


def cross(a, b):
    return tuple(a[j] * b[k] - a[k] * b[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def normalise(p):
    scale = gcd(*p) * (1 if next(x for x in p if x) > 0 else -1)
    return tuple(x // scale for x in p)


CROSSINGS = {}
for a, b in combinations(range(9), 2):
    p = normalise(cross(FORMS[a], FORMS[b]))
    CROSSINGS.setdefault(p, set()).update((a, b))


def permutations():
    for swap, a, b in product((False, True), (-1, 1), (-1, 1)):
        yield tuple(GRID.index((a*j, b*i) if swap else (a*i, b*j)) for i, j in GRID)


def permute(mask, perm):
    return sum(1 << perm[k] for k in range(9) if mask >> k & 1)


ACTIONS = [{m: permute(m, p) for m in range(512)} for p in permutations()]


def key(W, actions):
    return min(tuple(sorted(g[T] for T in W)) for g in actions)


def bases(A):
    indices = [k for k in range(9) if A >> k & 1]
    even_basis = [(1 << k) | (1 << indices[-1]) for k in indices[:-1]]
    for r in range(7):
        for pivots in combinations(range(6), r):
            entries = [(p, j) for p in pivots for j in range(p+1, 6) if j not in pivots]
            for coefficients in range(1 << len(entries)):
                rows = {p: even_basis[p] for p in pivots}
                for k, (p, j) in enumerate(entries):
                    if coefficients >> k & 1:
                        rows[p] ^= even_basis[j]
                yield tuple(rows.values())


def span(basis):
    return {reduce(xor, (v for v, bit in zip(basis, bits) if bit), 0)
            for bits in product((0, 1), repeat=len(basis))}


def local(labels):
    """Use nonzero inertia labels to return the singularity and local degree."""
    labels = [a for a in labels if a]
    n = len(labels)
    if n < 2:
        return None, 2**n
    distinct = len(set(labels))
    if distinct == 1:
        return ("A1" if n == 2 else "D4"), 2
    if n == 2:
        return None, 4
    if distinct == 2:
        return "A3", 4
    if reduce(xor, labels) == 0:
        return "Q4", 4
    return "A1", 8


def building_data(basis, W):
    r = len(basis)
    labels = [sum(1 << j for j, row in enumerate(basis) if row >> k & 1) for k in range(9)]
    support = {k for k, label in enumerate(labels) if label}
    mask = sum(1 << k for k in support)
    assert mask == reduce(or_, W, 0)
    n = len(support)
    degree = 2**r
    pg = sum(T.bit_count() == 6 for T in W)
    chi = 1 + pg
    sings = Counter()
    q4 = []
    e_open_lines = 2*n
    e_base_complement = 3-2*n
    e_crossings = 0
    for p, cells in CROSSINGS.items():
        branched = cells & support
        if len(branched) < 2:
            continue
        e_open_lines -= len(branched)
        e_base_complement += len(branched)-1
        singularity, local_degree = local([labels[k] for k in branched])
        above = degree//local_degree
        e_crossings += above
        if singularity:
            sings[singularity] += above
        if singularity == "Q4":
            q4.append(p)
    K2 = Fraction(degree * (n-6)**2, 4) - sings["Q4"]
    e = degree*e_base_complement + degree*e_open_lines//2 + e_crossings
    e += sum({"A1": 1, "A3": 3, "D4": 4, "Q4": 1}[t]*v for t, v in sings.items())
    assert K2 + e == 12*chi
    if n <= 5 or (n == 6 and q4):
        kind = "rational"
    elif n == 6:
        kind = "K3" if pg else "Enriques"
    elif not q4:
        kind = "general type"
    elif len(q4) == 1:
        kind = "properly elliptic"
    elif all(sum(a*b for a, b in zip(cross(*q4[:2]), p)) == 0 for p in q4[2:]):
        kind = ("K3" if pg else "Enriques") + " (non-minimal)"
    else:
        kind = "rational"
    return dict(r=r, n=n, pg=pg, chi=chi, K2=K2, e=e, sings=dict(sings), kind=kind), mask, q4


def basis_for(W):
    """Choose linearly independent character masks without row conventions."""
    basis, S = [], {0}
    for v in W:
        if v not in S:
            basis.append(v)
            S |= {s ^ v for s in S}
    assert S == set(W)
    return tuple(basis)


def main():
    source = Path("surfaces/quotients/catalogue.json")
    original = loads(source.read_text())
    stored = {(0, *r["W_masks"]): r for r in original["quotients"]}
    support_mismatches = 0
    q4_mismatches = 0
    for W, row in stored.items():
        data, mask, q4 = building_data(basis_for(W), W)
        assert all(row[field] == value for field, value in data.items()), W
        support_mismatches += row["supp"] != mask
        q4_mismatches += {normalise(p) for p in row["q4"]} != set(q4)
    print("JSON rows with correct numerical data", len(stored))
    print("JSON rows in inconsistent coordinates: supp =", support_mismatches, "Q4 locus =", q4_mismatches)
    seen = set()
    seven_line = Counter()
    max_ratio = 0
    for name, row in original["sevens"].items():
        A = row["mask"]
        stab = [g for g in ACTIONS if g[A] == A]
        counts = Counter()
        campedelli = []
        subspaces = set()
        for basis in bases(A):
            W = span(basis)
            raw = tuple(sorted(W))
            assert raw not in subspaces
            subspaces.add(raw)
            if raw != key(W, stab):
                continue
            seen.add(key(W, ACTIONS))
            data, mask, q4 = building_data(basis, W)
            kind = data["kind"]
            counts[kind] += 1
            if kind == "general type":
                max_ratio = max(max_ratio, Fraction(data["K2"], data["chi"]))
            if "non-minimal" in kind:
                M = normalise(cross(*q4[:2]))
                assert any(M == FORMS[k] for k in range(9) if A >> k & 1)
                seven_line[kind, len(basis), len(q4)] += 1
            if len(basis) == 3 and mask == A:
                labels = [sum(1 << j for j, T in enumerate(basis) if T >> k & 1) for k in range(9)]
                if len({v for v in labels if v}) == 7 and all(
                    local([labels[k] for k in cells])[1] == 8
                    for cells in CROSSINGS.values() if len(cells) == 3 and all(A >> k & 1 for k in cells)
                ):
                    assert (data["K2"], data["pg"], data["e"]) == (2, 0, 10)
                    campedelli.append(tuple(v for v in labels if v))
        assert len(subspaces) == 2825 and campedelli
        print(name, [counts[k] for k in ORDER], sum(counts.values()), "Campedelli", len(campedelli), campedelli[0])
    assert seen == set(stored)
    print("Seven-line data (kind, rank, Q4 points)", sorted(seven_line.items()))
    print("Maximum general-type K^2/chi", max_ratio)


if __name__ == "__main__":
    main()
