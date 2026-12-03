#!/usr/bin/env python3
"""Compare the line tables and canonically count quadratic conic pairs."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path


SYMMETRIES = tuple(product((False, True), (-1, 1), (-1, 1)))


def load(folder, filename):
    return json.loads((folder / filename).read_text())


def images(symmetry, cells):
    exchange, s, d = symmetry
    return tuple(sorted((s*j, d*i) if exchange else (s*i, d*j) for i, j in cells))


def line_key(line, cells):
    m, s, d = line
    keys = []
    for exchange, a, b in SYMMETRIES:
        coefficients = (m, a*d, b*s) if exchange else (m, a*s, b*d)
        pivot = next(v for v in coefficients if v)
        chart = tuple(Fraction(v, pivot) for v in coefficients)
        keys.append((chart, images((exchange, a, b), cells)))
    return min(keys)


def square_class(value):
    value = Fraction(value)
    n = abs(value.numerator * value.denominator)
    q, d = (1 if value > 0 else -1), 2
    while d*d <= n:
        while n % (d*d) == 0:
            n //= d*d
        d += 1
    return q*n


def span(values):
    group = {1}
    for value in values:
        value = Fraction(value)
        group |= {square_class(value*b) for b in group}
    return frozenset(group)


def compare_lines(census, geometry):
    a = load(census, "census_lines.json")
    b = load(geometry, "lines.json")
    configs = load(geometry, "configurations.json")["configurations"]
    expected = {}
    branches = Counter()
    for config in configs:
        for line in b["per_configuration"][config["name"]]:
            if line["genus"] > 1:
                continue
            k = config["k"]
            if line["branch"]:
                branches[k] += 1
                continue
            key = line_key(line["line"], config["cells"])
            data = (
                line["n"], line["n"]-1, line["genus"], line["components"],
                line["degenerate_all_nine"], span(t["kappa"] for t in line["kappa"]),
            )
            assert expected.setdefault(key, data) == data
    actual = {}
    for rec in a["records"]:
        key = line_key(rec["curve"]["equation"], rec["cells"])
        assert key not in actual
        actual[key] = (
            rec["B"], rec["r"], rec["genus"], rec["components"],
            bool(rec["degenerate"]), span(t["kappa"] for t in rec["relations"]),
        )
    assert actual == expected, (actual.keys()-expected.keys(), expected.keys()-actual.keys())
    print("Line records agree", sorted(Counter(len(cells) for _, cells in actual).items()))
    print("Geometry records over a retained cell line, before symmetry reduction", sorted(branches.items()))


def quadratic_pair_key(record):
    d = record["sqrt_d"]
    entries = [tuple(map(Fraction, entry)) for entry in record["matrix_exact"]]
    keys = []
    for symmetry in SYMMETRIES:
        exchange, s, t = symmetry
        perm = (0, 2, 1) if exchange else (0, 1, 2)
        signs = (1, s, t)
        for conjugate in (-1, 1):
            matrix = []
            for i, j in product(range(3), repeat=2):
                a, b = entries[3*perm[i]+perm[j]]
                scale = signs[i]*signs[j]
                matrix.append((scale*a, scale*b*conjugate))
            u, v = next((a, b) for a, b in matrix if a or b)
            norm = u*u-d*v*v
            chart = tuple(((a*u-d*b*v)/norm, (b*u-a*v)/norm) for a, b in matrix)
            keys.append((chart, images(symmetry, record["cells"])))
    return (d, min(keys))


def compare_quadratic_conics(folder):
    groups = defaultdict(set)
    records = load(folder, "census_conics_sage.json")["records"]
    for record in records:
        if record["conic_field_degree"] == 2:
            groups[(record["k"], record["canon_key"])].add(quadratic_pair_key(record))
    for k in sorted({k for k, _ in groups}):
        joint = set().union(*(v for (size, _), v in groups.items() if size == k))
        old_count = sum(size == k for size, _ in groups)
        collisions = sorted(len(v) for (size, _), v in groups.items() if size == k and len(v) > 1)
        print(f"{k} cells, old keys {old_count}, joint orbits {len(joint)}, collisions {collisions}")
        for (size, key), subgroups in groups.items():
            if size == k and len(subgroups) > 1:
                indices = {}
                for index, record in enumerate(records):
                    if record.get("canon_key") == key and record["k"] == k:
                        indices.setdefault(quadratic_pair_key(record), index)
                print("  representative source indices", list(indices.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census", type=Path)
    parser.add_argument("geometry", type=Path)
    args = parser.parse_args()
    compare_lines(args.census, args.geometry)
    compare_quadratic_conics(args.census)
