"""Merge the line, conic and quartic results into census.json (one record per orbit of
(curve, cell set) under the 8 board symmetries).

Run: .venv/bin/python search/low-degree/make_census.py   (seconds; needs census_lines.json,
census_conics.json, census_conics_sage.json, quartics_b0.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
BOARD = [[(1, 0), (-1, -1), (0, 1)], [(-1, 1), (0, 0), (1, -1)], [(0, -1), (1, 1), (-1, 0)]]


def mask(A):
    A = {tuple(c) for c in A}
    return '/'.join(''.join('X' if c in A else '.' for c in row) for row in BOARD)


def load(name):
    with open(os.path.join(HERE, name)) as fh:
        return json.load(fh)


KEEP = ['r', 'B', 'genus', 'components', 'relations', 'field_generators', 'components_over_Q',
        'branch_places', 'c0', 'model_cells', 'tower', 'tower_steps', 'genus_one', 'samples',
        'nondegenerate_sample_found', 'new_example_candidate']


def main():
    out = []
    lines = load('census_lines.json')
    for rec in lines['records']:
        r = {'curve_type': 'line', 'equation': rec['curve']['equation_text'],
             'param': rec['curve']['param'], 'param_vars': ['t', 'u'], 'curve_field': 'Q',
             'k': rec['k'], 'cells': rec['cells'], 'free_cells': rec['complement'], 'mask': rec['mask'],
             'orbit_size': rec['orbit_size'], 'degenerate': rec['degenerate'],
             'A_multiplicities_at_crossings': rec['A_multiplicities_at_crossings'],
             'complete_list': rec['k'] >= 7}
        r.update({k: rec[k] for k in KEEP if k in rec})
        out.append(r)
    conics = load('census_conics.json')
    for rec in conics['records']:
        if 'k' not in rec:
            continue
        r = {'curve_type': 'conic', 'equation': rec['curve']['equation'],
             'param': rec['curve'].get('param'), 'param_vars': ['t', 'u'], 'curve_field': 'Q',
             'conic_matrix': rec['curve']['matrix'], 'tangent_cells_all_nine': rec['curve']['tangent_cells'],
             'k': rec['k'], 'cells': rec['cells'], 'free_cells': rec['complement'], 'mask': rec['mask'],
             'degenerate': rec['degenerate'], 'complete_list': rec['k'] >= 7}
        r.update({k: rec[k] for k in KEEP if k in rec})
        out.append(r)
    sage = load('census_conics_sage.json')
    seen_alg = set()
    for rec in sage['records']:
        if rec['conic_field_degree'] == 1:
            continue  # rational conics: already above (cross-checked in REPORT section 4.2)
        if rec['canon_key'] in seen_alg:
            continue
        seen_alg.add(rec['canon_key'])
        r = {'curve_type': 'conic', 'equation': None, 'sqrt_d': rec['sqrt_d'],
             'conic_matrix_exact': rec['matrix_exact'],
             'conic_matrix_note': 'symmetric matrix (row-major) of the conic X^T M X = 0, X = (m, S, D); '
                                  'entry [a, b] means a + b*sqrt(d)',
             'curve_field': rec['conic_field'], 'curve_field_degree': rec['conic_field_degree'],
             'param': None, 'k': rec['k'], 'cells': rec['cells'],
             'free_cells': [list(c) for c in CELLS if list(c) not in rec['cells']],
             'mask': mask(rec['cells']), 'r': rec['r'], 'B': rec['B'], 'genus': rec['genus'],
             'tangent_cells_all_nine': rec['tangent_cells'],
             'components_over_Q': False,
             'note': 'conic not defined over Q: at most 4 rational points (C meets its conjugate); '
                     'one record per orbit under the board symmetries and Galois conjugation',
             'complete_list': True}
        out.append(r)
    q = load('quartics_b0.json')
    phi = '(m^2 + 4*m*S - 3*S^2 - D^2)^2 - 8*S^2*((m - S)^2 - D^2)'
    for rec in q['nonempty']:
        A = rec['A']
        out.append({'curve_type': 'quartic, geometric genus 1, two cusps at (1:0:1) and (-1:0:1)',
                    'equation': phi + ' = 0', 'param': None, 'curve_field': 'Q', 'k': 7, 'cells': A,
                    'free_cells': [list(c) for c in CELLS if list(c) not in A], 'mask': mask(A),
                    'B': 0, 'genus': 1, 'r': 2,
                    'relations': [{'cells': [[-1, -1], [-1, 1]], 'kappa': 2},
                                  {'cells': [[0, -1], [0, 1]], 'kappa': 3},
                                  {'cells': [[1, -1], [1, 1]], 'kappa': 6}],
                    'field_generators': [2, 3], 'components_over_Q': False,
                    'degenerate': [], 'complete_list': True,
                    'note': 'only rational points with non-zero A-entries lie over the cusps, which lie on S = 0 '
                            '(repeated entries)'})
    with open(os.path.join(HERE, 'census.json'), 'w') as fh:
        json.dump({'description': 'Curves of degree <= 2, and genus-one quartics with B = 0, whose lift to '
                                  'X_A has geometric genus <= 1; one record per orbit of (curve, cell set) under '
                                  'the board symmetries (algebraic conics: one record per conic). Cells are (i, j) '
                                  'with entry m + i*S + j*D; mask rows are the board rows. complete_list = the '
                                  'list of this curve type is proved complete for this k (REPORT.md).',
                   'records': out}, fh, indent=1)
    from collections import Counter
    print(Counter((r['curve_type'][:7], r['k'], r['genus'], r['components_over_Q']) for r in out))


if __name__ == '__main__':
    main()
