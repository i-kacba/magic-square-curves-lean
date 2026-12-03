"""Check numerical invariants and finite-field counts using integer arithmetic."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb

from audit_geometry import det, dot, incidence, load, named_configurations


def projective_points(k, p):
    for leading in range(k):
        for tail in product(range(p), repeat=k - leading - 1):
            yield (0,) * leading + (1,) + tail


def plane_counts(forms, p):
    squares = {i * i % p for i in range(1, p)}
    pts = nodes = 0
    strata = Counter()
    for P in projective_points(3, p):
        vals = [dot(a, P) % p for a in forms]
        nonzero = [v for v in vals if v]
        zeros = len(forms) - len(nonzero)
        strata[zeros] += 1
        if all((v in squares) == (nonzero[0] in squares) for v in nonzero):
            lifts = 2 ** (len(nonzero) - 1)
            pts += lifts
            if zeros == 3:
                nodes += lifts
    return pts, nodes, strata


def check_brute_force(forms, p):
    basis_indices = next(t for t in combinations(range(len(forms)), 3)
                         if det(*(forms[i] for i in t)) % p)
    a, b, c = basis = tuple(forms[i] for i in basis_indices)
    inv = pow(det(*basis), -1, p)
    weights = [(det(d, b, c) * inv % p, det(a, d, c) * inv % p, det(a, b, d) * inv % p)
               for d in forms]
    good = singular = 0
    for x in projective_points(len(forms), p):
        z = tuple(x[i] ** 2 % p for i in basis_indices)
        if all(dot(w, z) % p == v ** 2 % p for w, v in zip(weights, x)):
            good += 1
            singular += x.count(0) == 3
    return good, singular


def main():
    configurations = named_configurations()
    tested = load("pointcounts")
    for row in load("invariants"):
        name, k = row["name"], row["k"]
        forms, _, _, t2, t3 = configurations[name]
        assert Counter(map(len, incidence(forms).values())) == Counter({2: t2, 3: t3})
        assert t2 + 3 * t3 == comb(k, 2)
        nodes = t3 * 2 ** (k - 4)
        degree = 2 ** (k - 3)
        k_sq = (k - 6) ** 2 * degree
        c2 = (comb(k, 2) - 2 * k * (k - 3) + 2 * (k - 3) * (k - 2)) * degree
        chi, residual = divmod(k_sq + c2, 12)
        assert residual == 0
        pg = sum(comb(k, 2 * i) * comb(i - 1, 2) for i in range(3, k // 2 + 1))
        b2 = c2 - 2
        expected = dict(t2=t2, t3=t3, nodes=nodes, degree_in_P=degree, K2=k_sq, c2=c2, chi=chi,
                        pg=pg, q=0, b2=b2, h11=b2 - 2 * pg, signature=(k_sq - 2 * c2) // 3,
                        e_singular_surface=c2 - nodes, c1sq_minus_c2=k_sq - c2)
        assert all(row[field] == value for field, value in expected.items()), name
        if k >= 7:
            gap = c2 - k_sq
            thresholds = ("btva_lmin", "rr14_min", "bdo_corrected_min", "miyaoka_max_nodes")
            assert tuple(row[key] for key in thresholds) == (
                9 * gap // 8 + 1, 4 * gap // 3 + 1, 18 * gap // 11 + 1, 2 * (3 * c2 - k_sq) // 9)
            assert Fraction(row["orbifold_c2"]) == c2 - Fraction(3, 2) * nodes
            branch_nodes = (t3 // 2 * 2) * 2 ** (k - 4)
            assert row["even_cover_branch_nodes"] == branch_nodes
            assert row["even_cover_K2"] == 2 * k_sq
            assert row["even_cover_c2"] == 2 * c2 - 3 * branch_nodes
        # Count on strata of the value plane using the number of rational lines
        # through each point, then evaluate the resulting polynomials at p = 1.
        f1 = 2 * t2 + 3 * t3
        polys = [(1, 1 - k, 1 - k + f1 - t2 - t3), (0, k, k - f1), (0, 0, t2), (0, 0, t3)]
        e_sing = sum(sum(poly) * 2 ** (k - 1 - j) for j, poly in enumerate(polys))
        assert e_sing + nodes == c2
        if name not in tested:
            continue
        euler = tested[name]["euler"]
        assert (euler["e_singular"], euler["e_resolution"]) == (e_sing, c2)
        assert [tuple(euler["stratum_polynomials"][str(j)]) for j in range(4)] == polys
        for test in tested[name]["brute_force"] + tested[name]["weil"]:
            p = test["p"]
            pts, sing, strata = plane_counts(forms, p)
            assert [strata[j] for j in range(4)] == [a * p * p + b * p + c for a, b, c in polys]
            if "singular_points" in test:
                assert (test["points"], test["singular_points"]) == (pts, sing)
            else:
                assert test["points_resolution"] == pts + p * sing
                assert test["a_p"] == pts + p * sing - 1 - p ** 2
                assert abs(test["a_p"]) <= p * b2

    forms = configurations["7a"][0]
    brute = check_brute_force(forms, 5)
    assert brute == plane_counts(forms, 5)[:2]
    print("Independent brute-force count for 7a over F_5 (points, nodes):", brute)
    print("All 28 numerical-invariant records and all point-count records in scope agree.")


if __name__ == "__main__":
    main()
