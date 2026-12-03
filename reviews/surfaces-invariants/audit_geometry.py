"""Independent exact census and comparison with the published JSON files."""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path
from string import ascii_lowercase


DATA = Path(__file__).resolve().parents[2] / "surfaces" / "invariants"
GRID = tuple((1, i, j) for i, j in product(range(-1, 2), repeat=2))
BOARD = ((1, 1, 0), (1, -1, -1), (1, 0, 1), (1, -1, 1), (1, 0, 0),
         (1, 1, -1), (1, 0, -1), (1, 1, 1), (1, -1, 0))


def load(name):
    return json.loads((DATA / f"{name}.json").read_text())


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det(a, b, c):
    return dot(a, cross(b, c))


def projective(a):
    d = gcd(*a)
    assert d
    if next(x for x in a if x) < 0:
        d = -d
    return tuple(x // d for x in a)


def incidence(forms):
    points = {projective(cross(a, b)) for a, b in combinations(forms, 2)}
    return {p: frozenset(a for a in forms if dot(p, a) == 0) for p in points}


def board_action(a, swap, s, t):
    m, i, j = a
    if swap:
        return m, s * j, t * i
    return m, s * i, t * j


def named_configurations():
    orbit_counts = []
    names = {}
    for k in range(10):
        orbits = {}
        for released in combinations(GRID, 9 - k):
            orbit = {tuple(sorted(board_action(a, *g) for a in released))
                     for g in product((False, True), (1, -1), (1, -1))}
            orbits[min(orbit)] = orbit
        orbit_counts.append(len(orbits))
        if k < 6:
            continue
        items = []
        for released, orbit in orbits.items():
            forms = tuple(a for a in GRID if a not in released)
            counts = Counter(map(len, incidence(forms).values()))
            items.append((-counts[3], released, forms, len(orbit), counts[2]))
        for suffix, (neg_t3, released, forms, size, t2) in zip(ascii_lowercase, sorted(items)):
            names[f"{k}{suffix}"] = (forms, released, size, t2, -neg_t3)
    assert orbit_counts == [1, 3, 8, 16, 23, 23, 16, 8, 3, 1]
    return names


def rational_square(q):
    return q > 0 and isqrt(q.numerator) ** 2 == q.numerator and isqrt(q.denominator) ** 2 == q.denominator


def square_class(q):
    value = abs(q.numerator * q.denominator)
    divisor = max(n for n in range(1, isqrt(value) + 1) if value % (n * n) == 0)
    return q.numerator * q.denominator // (divisor * divisor)


def multiplier(a, b):
    """Return q where a = q b, given proportional nonzero vectors."""
    j = next(j for j, v in enumerate(b) if v)
    q = Fraction(a[j], b[j])
    assert all(x == q * y for x, y in zip(a, b))
    return q


def line_profile(line, forms):
    groups = defaultdict(list)
    for a in forms:
        p = cross(line, a)
        if any(p):
            groups[projective(p)].append(a)
    ratios = {(a[1:], b[1:]): multiplier(cross(line, b), cross(line, a))
              for group in groups.values() for a, b in combinations(group, 2)}
    return len(groups), ratios


def compare_line_census(names):
    points = incidence(GRID)
    assert Counter(map(len, points.values())) == {2: 12, 3: 8}
    assert {abs(det(*t)) for t in combinations(GRID, 3)} == set(range(5))
    joining = {projective(cross(p, q)) for p, q in combinations(points, 2)}
    coincidence = {projective(tuple(x - y for x, y in zip(a, b)))
                   for a, b in combinations(GRID, 2)}
    boundary = set(GRID) | coincidence
    special = joining | boundary
    assert len(boundary) == 17

    data = load("lines")
    assert {projective(r["line"]) for r in data["special_lines"]} == special
    print("joining, coincidence, special:", len(joining), len(coincidence), len(special))
    for item in data["special_lines"]:
        line = projective(item["line"])
        assert {projective(p) for p in item["multiple_points"]} == {p for p in points if dot(p, line) == 0}

    eligible = set()
    for name, (forms, _, _, _, _) in names.items():
        k = len(forms)
        rows = {projective(r["line"]): r for r in data["per_configuration"][name]}
        assert rows.keys() == special
        counts = [0, 0, 0, 0]
        witness_classes = Counter()
        for line in sorted(special):
            n, ratios = line_profile(line, forms)
            r = rows[line]
            branch = line in forms
            genus = 1 + Fraction(2 ** n, 8) * (n - 4)
            count = 2 ** (k - n - branch)
            degenerate = line in boundary
            assert (r["n"], r["branch"], r["genus"], r["components"], r["degenerate_all_nine"]) == (
                n, branch, genus, count, degenerate)
            assert r["degenerate_within_A"] == (branch or any(q == 1 for q in ratios.values()))
            assert list(map(Fraction, (r["degree"], r["KC"], r["C2"]))) == [
                2 ** (n - 2), (k - 6) * 2 ** (n - 2), 2 ** (n - 2) * (n - k + 2)]
            # The original data uses a spanning star in each proportional group.
            for record in r["kappa"]:
                pair = tuple(map(tuple, record["cells"]))
                q = ratios[pair] if pair in ratios else 1 / ratios[pair[::-1]]
                assert q == Fraction(record["kappa"])
                assert square_class(q) == record["square_class"]
            assert len(r["kappa"]) == k - branch - n
            assert r["rational_points_possible"] == all(map(rational_square, ratios.values()))
            if genus > 1:
                continue
            counts[2 * (not degenerate) + int(genus)] += count
            if k >= 7 and not degenerate:
                pair, q = next((pair, q) for pair, q in sorted(ratios.items()) if not rational_square(q))
                witness_classes[square_class(q)] += 1
                print(f"  {name} {line} g={genus}  {pair[1]}/{pair[0]} = {q}")
        print(f"{name}: {counts}; witness square classes {sorted(witness_classes.items())}")

    eligible_counts = []
    for k in (7, 8, 9):
        by_k = {line for line in special for forms in combinations(GRID, k) if line_profile(line, forms)[0] <= 4}
        eligible_counts.append((len(by_k), len(by_k - boundary)))
        print(f"eligible for k={k}: {len(by_k)}; outside boundary: {len(by_k - boundary)}")
        eligible |= by_k
    assert eligible_counts == [(41, 28), (17, 8), (3, 0)] and len(eligible) == 41
    line = (1, -3, -2)
    assert line in special - boundary and line_profile(line, names["7a"][0]) == (7, {})
    print("eligible union:", len(eligible), "excluded:", sorted(special - eligible))


def projective_maps(source, target):
    """Enumerate incidence bijections, then verify them in projective coordinates."""
    source_triples = {s for s in incidence(source).values() if len(s) == 3}
    target_triples = {s for s in incidence(target).values() if len(s) == 3}
    if len(source_triples) != len(target_triples):
        return []
    both = [(a, sum(a in s for s in source_triples)) for a in source]
    target_degrees = {b: sum(b in s for s in target_triples) for b in target}
    if Counter(d for a, d in both) != Counter(target_degrees.values()):
        return []
    frame = next(t for t in combinations(source, 4) if all(det(*u) for u in combinations(t, 3)))

    def coordinates(a, basis):
        u, v, w = basis
        return det(a, v, w), det(u, a, w), det(u, v, a)

    source_frame_coords = coordinates(frame[3], frame[:3])
    normal_source = {a: tuple(Fraction(x, y) for x, y in
                             zip(coordinates(a, frame[:3]), source_frame_coords)) for a in source}
    matches = []
    for images in product(*(tuple(b for b in target if target_degrees[b] == d) for a, d in both)):
        if len(set(images)) != len(images):
            continue
        mapping = dict(zip(source, images))
        if any(frozenset(mapping[a] for a in s) not in target_triples for s in source_triples):
            continue
        frame_image = tuple(mapping[a] for a in frame)
        target_frame_coords = coordinates(frame_image[3], frame_image[:3])
        scales = []
        for a in source:
            x = normal_source[a]
            y = tuple(Fraction(u, v) for u, v in
                      zip(coordinates(mapping[a], frame_image[:3]), target_frame_coords))
            j = next(j for j, v in enumerate(y) if v)
            scale = x[j] / y[j]
            if any(u != scale * v for u, v in zip(x, y)):
                break
            scales.append(scale)
        else:
            matches.append(tuple(sorted({square_class(q / scales[0]) for q in scales})))
    return sorted(matches)


def compare_configurations(names):
    config = load("configurations")
    rows = {r["name"]: r for r in config["configurations"]}
    assert rows.keys() == names.keys()
    for name, (forms, released, size, t2, t3) in names.items():
        row = rows[name]
        assert (row["cells"], row["released"], row["orbit_size"], row["t2"], row["t3"], row["nodes"]) == (
            [list(a[1:]) for a in forms], [list(a[1:]) for a in released], size, t2, t3,
            t3 * 2 ** (len(forms) - 4))
        board = "".join("S" if a in forms else "." for a in BOARD)
        assert row["board"] == "/".join(board[i:i + 3] for i in (0, 3, 6))
        auts = projective_maps(forms, forms)
        assert len(auts) == row["aut_arrangement_order"]
        assert auts.count((1,)) == row["aut_arrangement_twist_free_order"]
    expected = {tuple(r["configurations"]): r for r in config["coincidences"]}
    found = set()
    for (n1, (a, *_)), (n2, (b, *_)) in combinations(names.items(), 2):
        if len(a) != len(b):
            continue
        matches = projective_maps(a, b)
        if matches:
            found.add((n1, n2))
            row = expected[n1, n2]
            assert len(matches) == row["number_of_equivalences"]
            assert sorted(set(matches)) == list(map(tuple, row["square_classes_of_nu_ratios"]))
            assert ((1,) in matches) == row["isomorphic_over_Q"]
            print(n1, n2, len(matches), sorted(set(matches)))
    assert found == expected.keys()

    cuboid = {"a": (1, 0, 0), "b": (0, 1, 0), "c": (0, 0, 1), "a+b": (1, 1, 0),
              "b+c": (0, 1, 1), "c+a": (1, 0, 1), "a+b+c": (1, 1, 1)}
    assert Counter(map(len, incidence(cuboid.values()).values())) == {2: 3, 3: 6}
    for row in load("cuboid")["six_line_matches"]:
        sub = tuple(a for label, a in cuboid.items() if label != row["dropped"])
        assert row["t3"] == Counter(map(len, incidence(sub).values()))[3]
        matches = []
        for name, (forms, *_) in names.items():
            if len(forms) == 6 and (scales := projective_maps(sub, forms)):
                matches.append([name, len(scales), list(map(list, sorted(set(scales))))])
        assert matches == row["matches"]
        print("cuboid minus", row["dropped"], matches)


if __name__ == "__main__":
    configurations = named_configurations()
    compare_line_census(configurations)
    compare_configurations(configurations)
