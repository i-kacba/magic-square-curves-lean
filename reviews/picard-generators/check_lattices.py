"""Audit the published Gram and orbit-sum lattices over exact rings."""

import json
from itertools import product
from pathlib import Path

from flint import fmpq, fmpq_mat, fmpz_mat


ROOT = Path(__file__).resolve().parents[2] / 'surfaces/picard'
TYPES = tuple('7' + letter for letter in 'abcdefgh')
RANKS = (60, 57, 61, 56, 56, 58, 54, 54)
INV_RANKS = (33, 32, 32, 32, 30, 36, 31, 30)
DETS = (2**41, -2**37, -3*2**38, -2**37, -3*2**36, -3*2**38, 2**37, -3*2**36)
EXPECTED_CHARS = [
    (0,0,6,9,33,12,0,0), (0,1,4,7,32,10,2,1), (0,1,8,4,32,13,1,2), (0,3,1,9,32,4,5,2),
    (0,2,4,6,30,7,4,3), (0,2,0,13,36,0,7,0), (0,0,2,1,31,12,4,4), (0,2,0,1,30,8,9,4),
]
RADICANDS = (-6, -3, -2, -1, 1, 2, 3, 6)


def load(stem):
    return json.loads((ROOT / (stem + '.json')).read_text())


def submatrix(matrix, rows, columns):
    return [[matrix[i, j] for j in columns] for i in rows]


def dot(row, matrix, col):
    return (fmpq_mat([row]) * matrix * fmpq_mat([col]).transpose())[0, 0]


def independent_columns(matrix):
    echelon, rank = matrix.rref()
    pivots = [next(j for j in range(matrix.ncols()) if echelon[i,j]) for i in range(rank)]
    return rank, pivots


def exact_inertia(matrix):
    echelon, _, rank = matrix.rref()
    pivots = [next(j for j in range(matrix.ncols()) if echelon[i, j]) for i in range(rank)]
    # Independent columns also give a basis modulo the radical, so the principal submatrix is nonsingular.
    work = fmpq_mat(submatrix(matrix, pivots, pivots)).tolist()
    signs = [0, 0]
    for k in range(rank):
        if not work[k][k]:
            other = next((i for i in range(k+1, rank) if work[i][i]), None)
            if other is None:
                i, j = next((i,j) for i in range(k, rank) for j in range(i+1, rank) if work[i][j])
                work[i] = [a+b for a,b in zip(work[i], work[j])]
                for row in work:
                    row[i] += row[j]
                other = i
            work[k], work[other] = work[other], work[k]
            for row in work:
                row[k], row[other] = row[other], row[k]
        pivot = work[k][k]
        signs[pivot < 0] += 1
        for i in range(k+1, rank):
            factor = work[i][k] / pivot
            for j in range(i, rank):
                work[i][j] -= factor * work[k][j]
                work[j][i] = work[i][j]
    return (*signs, matrix.ncols() - rank)


def sign(radical, bits):
    return (-1)**sum(bit for bit, symbol in zip(bits, (-1, 2, 3))
                     if (radical < 0 if symbol == -1 else radical % symbol == 0))


def label(g):
    if g['kind'] == 'node':
        vals = tuple(sorted(g['eps'].items()))
        return ('node', tuple(g['triple']), vals)
    return ('comp', g['curve'], g['mask'])


def permutation(generators, bits):
    indices = {label(g): i for i,g in enumerate(generators)}
    out = []
    for g in generators:
        kind, first, second = label(g)
        if kind == 'node':
            signed = [(d, eps*sign(g['sqf_l'][d], bits)) for d,eps in second]
            anchor = signed[0][1]
            second = tuple((d, eps*anchor) for d,eps in signed)
        else:
            second ^= sum(1 << i for i, radical in enumerate(g['basis_c']) if sign(radical, bits) < 0)
        out.append(indices[(kind, first, second)])
    assert sorted(out) == list(range(len(generators)))
    return out


def check(name, rank, invrank, det, chars):
    rows = load('xa_'+name+'_gram')
    size = len(rows)
    assert all(len(row) == size and all(type(x) is int for x in row) for row in rows)
    assert all(rows[i][j] == rows[j][i] and (i == j or rows[i][j] >= 0)
               for i in range(size) for j in range(i, size))
    gram = fmpz_mat(rows)
    inertia = exact_inertia(gram)
    assert inertia == (1, rank-1, size-rank), (name, inertia)
    print(name, 'Gram size and inertia', size, inertia, flush=True)

    gens = load('xa_'+name+'_gens')
    for g in gens:
        radicals = g['sqf_l'].values() if g['kind'] == 'node' else g['basis_c']
        assert all(r in RADICANDS for r in radicals)
    gal = {bits:permutation(gens,bits) for bits in product(range(2),repeat=3)}
    assert all(rows[i][j] == rows[p[i]][p[j]] for p in gal.values()
               for i in range(size) for j in range(i,size))

    # From the projected pairing: if P is the character projector, rank(PG) is its multiplicity
    # after quotienting by the radical. Avoid a 300x300 rank by using independent columns of G.
    reduced, _, rk = gram.rref()
    pivots = [next(j for j in range(size) if reduced[i,j]) for i in range(rk)]
    actual_chars = []
    for radical in RADICANDS:
        projected = fmpz_mat([
            [sum(sign(radical,bits)*rows[perm[i]][j] for bits,perm in gal.items()) for j in pivots]
            for i in range(size)
        ])
        actual_chars.append(projected.rank())
    assert tuple(actual_chars) == chars
    print(name, 'Galois character multiplicities', actual_chars, flush=True)

    inv = load('inv_'+name)
    b = fmpq_mat([[fmpq(row.get(str(j), '0')) for j in range(size)] for row in inv['basis']])
    m = fmpq_mat(gram)
    mb = m * b.transpose()
    inv_gram = b * mb
    assert inv_gram == fmpq_mat([[fmpq(x) for x in row] for row in inv['gram']])
    assert inv_gram.nrows() == invrank and inv_gram.det() == det == int(inv['det'])
    k = [fmpq(x) for x in inv['K']]
    k_rows = fmpq_mat([k]) * b
    assert dot(k, inv_gram, k) == 16
    k_pairings = k_rows*m
    assert all(k_pairings[0, i] == (0 if g['kind']=='node' else 32*g['deg']//g['n'])
               for i,g in enumerate(gens))
    # Identify K against the independent hyperplane construction, then check all orbit coordinates.
    for i, g in enumerate(gens):
        if g['kind'] != 'comp' or g['deg'] != 1:
            continue
        members = [j for j,h in enumerate(gens) if h['kind']=='comp' and h['curve']==g['curve']]
        if all(not sum(rows[n][j] for j in members) for n,node in enumerate(gens) if node['kind']=='node'):
            assert all(k_pairings[0,j] == fmpq(sum(rows[i][j] for i in members),2) for j in range(size))
            break
    else:
        raise AssertionError('missing hyperplane witness')

    pending = set(range(size))
    orbits = []
    while pending:
        i = min(pending)
        orbit = {p[i] for p in gal.values()}
        pending -= orbit
        orbits.append(orbit)
    assert len(orbits) == len(inv['curves'])
    basis_coordinates = []
    for record, orbit in zip(inv['curves'], orbits):
        coords = [fmpq(x) for x in record['coords']]
        assert all(x.q==1 for x in coords) and record['size'] == len(orbit)
        linear = fmpq_mat([coords]) * mb.transpose()
        assert all(linear[0, j] == sum(rows[i][j] for i in orbit) for j in range(size))
        assert dot(coords, inv_gram, coords) == fmpq(record['self'])
        assert dot(k, inv_gram, coords) == fmpq(record['K_deg'])
        basis_coordinates.append([int(x.p) for x in coords])
    basis_coordinates.append([int(x.p) for x in k])
    hnf = fmpz_mat(basis_coordinates).hnf()
    assert hnf.tolist()[:invrank] == [[int(i==j) for j in range(invrank)] for i in range(invrank)]
    print(name, 'orbit lattice', invrank, 'det', det, flush=True)
    # Compare orbit sums with the fixed part of the full exhibited lattice.
    # Row coordinates are intersections with independent original columns.
    grid = submatrix(gram, range(size), pivots) + [[int(k_pairings[0,j].p) for j in pivots]]
    hnf_full, transform = fmpz_mat(grid).hnf(transform=True)
    full_basis = fmpq_mat(submatrix(hnf_full, range(rk), range(rk)))
    transform = fmpz_mat(submatrix(transform, range(rk), range(size+1)))
    full_to_grid = full_basis.inv()
    action_constraints = [[] for _ in range(rk)]
    for bits in [(1,0,0), (0,1,0), (0,0,1)]:
        permuted = fmpz_mat([grid[i] for i in gal[bits]] + [grid[-1]])
        action = fmpq_mat(transform * permuted) * full_to_grid
        for i in range(rk):
            assert all(action[i,j].q == 1 for j in range(rk))
            action_constraints[i].extend(int(action[i,j].p)-int(i==j) for j in range(rk))
    normal, kernel_transform = fmpz_mat(action_constraints).hnf(transform=True)
    null_basis = [i for i in range(rk) if not any(normal.tolist()[i])]
    assert len(null_basis) == invrank
    fixed_z = fmpq_mat(submatrix(kernel_transform, null_basis, range(rk)))
    fixed = fixed_z * full_basis
    orbit_gram_coords = fmpq_mat(submatrix(b*m, range(invrank), pivots))
    # Solve inclusion of the orbit lattice with an invertible coordinate minor.
    _, minor_columns = independent_columns(fixed)
    fix_minor = fmpq_mat(submatrix(fixed,range(invrank),minor_columns))
    orb_minor = fmpq_mat(submatrix(orbit_gram_coords,range(invrank),minor_columns))
    transition = orb_minor * fix_minor.inv()
    assert transition * fixed == orbit_gram_coords
    assert all(x.q==1 for row in transition.tolist() for x in row)
    index = abs(int(transition.det().p))
    print(name, 'index of orbit lattice in fixed part of exhibited lattice', index, flush=True)
    if name == '7a':
        assert index == 2
        half_indices = [5,7,13,14,17,19,21,22,23,24]
        half = fmpq_mat([[fmpq(int(j in half_indices),2) for j in range(invrank)]])
        half_grid = half * orbit_gram_coords
        assert all(x.q==1 for x in (half_grid*full_to_grid).tolist()[0])
        assert all(x.q==1 for x in (half*transition).tolist()[0])
        print(name, 'fractional invariant coordinate witness: half the sum at',half_indices,flush=True)
    else:
        assert index == 1



if __name__ == '__main__':
    for inputs in zip(TYPES, RANKS, INV_RANKS, DETS, EXPECTED_CHARS):
        check(*inputs)
