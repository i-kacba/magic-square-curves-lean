#!/usr/bin/env python3
"""Recompute conic contact masks and constant square classes over the base field."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from random import Random

from sage.all import QQ, QuadraticField, matrix, prod, squarefree_part, vector


SEED = 7216


def line(cell):
    return vector(QQ, (1, *cell))


def point_key(point):
    return tuple(point / next(x for x in point if x))


def conic_matrix(record):
    if record["conic_field_degree"] == 1:
        return matrix(QQ, 3, 3, [QQ(x) for x in record["matrix"]])
    K = QuadraticField(record["sqrt_d"], "a")
    return matrix(K, 3, 3, [QQ(a)+QQ(b)*K.gen() for a, b in record["matrix_exact"]])


def tangent_and_masks(M, cells):
    dual = M.adjugate()
    tangents = {c for c in cells if line(c)*dual*line(c) == 0}
    secants = [c for c in cells if c not in tangents]
    masks = {c: set() for c in cells}
    # Distinct lines can share a root only at their arrangement crossing.
    for a, b in combinations(secants, 2):
        P = line(a).cross_product(line(b))
        if P*M*P == 0:
            key = point_key(P)
            masks[a].add(key)
            masks[b].add(key)
    for c in secants:
        for i in range(2-len(masks[c])):
            masks[c].add((c, i))
        assert len(masks[c]) == 2
    return tangents, masks


def point_off_lines(M, cells, tangent):
    K = M.base_ring()
    P = M.adjugate()*line(tangent)
    assert P*M*P == 0
    pivot = next(i for i, x in enumerate(P) if x)
    direction = [vector(K, [int(i == j) for j in range(3)]) for i in range(3) if i != pivot]
    for n in range(40):
        R = direction[0]+n*direction[1]
        Q = (R*M*R)*P-2*(P*M*R)*R
        if any(Q) and all(line(c)*Q != 0 for c in cells):
            assert Q*M*Q == 0
            return Q
    raise ArithmeticError("no point on the parametrized conic outside the cell lines")


def arithmetic(M, cells):
    tangents, masks = tangent_and_masks(M, cells)
    Q = point_off_lines(M, cells, min(tangents))
    values = {c: line(c)*Q for c in cells}
    constants = []
    for size in range(2, len(cells)+1, 2):
        for choice in combinations(cells, size):
            odd = set()
            for c in choice:
                odd.symmetric_difference_update(masks[c])
            if not odd:
                constants.append(prod(values[c] for c in choice))
    relations = len(constants)+1
    rank = len(cells)-relations.bit_length()
    assert relations == 2**(len(cells)-1-rank)
    branch = len(set().union(*masks.values()))
    representatives = [M.base_ring()(1)]
    for value in constants:
        if not any((value/w).is_square() for w in representatives):
            representatives.append(value)
    return branch, rank, representatives


def q_group(values):
    group = {1}
    for q in values:
        q = QQ(q)
        representative = squarefree_part(q.numerator()*q.denominator())
        group |= {squarefree_part(representative*t) for t in group}
    return group


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census", type=Path)
    parser.add_argument("--all-quadratic", action="store_true")
    args = parser.parse_args()
    data = json.loads((args.census / "census_conics_sage.json").read_text())["records"]
    rational = [(i, rec) for i, rec in enumerate(data) if rec["conic_field_degree"] == 1]
    for _, rec in rational:
        cells = tuple(map(tuple, rec["cells"]))
        B, rank, constants = arithmetic(conic_matrix(rec), cells)
        assert (B, rank) == (rec["B"], rec["r"])
        observed = q_group(constants)
        assert observed == q_group(rec["kappa_classes"]) and len(observed) > 1
    print(f"All {len(rational)} rational pairs agree in branch count, rank and constant subgroup", flush=True)

    center = (0, 0)
    hourglass = tuple(c for c in sorted((i, j) for i in [-1, 0, 1] for j in [-1, 0, 1])
                      if c not in {(-1, 1), (1, -1)})
    M = matrix(QQ, [[3, 0, 0], [0, -4, -2], [0, -2, -4]])
    B, rank, constants = arithmetic(M, hourglass)
    assert center in hourglass and (B, rank) == (2, 1) and q_group(constants) == {1, 3}
    print("Hourglass B = 2, rank = 1, 32 components, constant subgroup {1, 3}", flush=True)

    quadratic = [(i, rec) for i, rec in enumerate(data) if rec["conic_field_degree"] == 2]
    rng = Random(SEED)
    sample = set()
    for d in sorted({rec["sqrt_d"] for _, rec in quadratic}):
        i, rec = rng.choice([(i, rec) for i, rec in quadratic if rec["sqrt_d"] == d])
        sample.add(i)
    rank_counts = Counter()
    outside = []
    for i, rec in quadratic:
        if i not in sample and not args.all_quadratic:
            continue
        cells = tuple(map(tuple, rec["cells"]))
        B, rank, constants = arithmetic(conic_matrix(rec), cells)
        assert (B, rank) == (rec["B"], rec["r"])
        rank_counts[rec["k"], len(constants).bit_length()-1] += 1
        if any(not any((value/q).is_square() for q in (-6, -3, -2, -1, 1, 2, 3, 6))
               for value in constants):
            outside.append(i)
        if i in sample:
            print(f"Quadratic record {i}, d={rec['sqrt_d']}, B={B}, rank={rank}, constants {constants}", flush=True)
    print("Relative constant ranks (k, rank)", sorted(rank_counts.items()))
    print("Quadratic records with component field outside Q(i, sqrt(2), sqrt(3))", outside)
