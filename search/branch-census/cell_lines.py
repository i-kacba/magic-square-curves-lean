"""Curves of X_A over the cell lines of A (REPORT.md §4.1): over l_c, c in A, the lift lies in
{x_c = 0} and is the cover of the line defined by A - {c}.  Run with Sage's Python.

    sage-python -B cell_lines.py > cell_lines.json
"""
import json

from sage.all import QQ, PolynomialRing, matrix

import lift
from census_run import ALL, config_cells
from arrangement import cells_key


def line_param(c):
    """A parametrisation t -> (m, S, D) of the cell line m + i S + j D = 0 by linear polynomials."""
    R = PolynomialRing(QQ, 't')
    t = R.gen()
    i, j = c
    # kernel of (1, i, j): two independent vectors
    K = matrix(QQ, [[1, i, j]]).right_kernel().basis()
    v, w = K[0], K[1]
    m, S, D = [v[k] + w[k] * t for k in range(3)]
    return m, S, D


def main():
    cells = config_cells()
    out = []
    for name in ALL + ['9a']:
        A = sorted(cells[name])
        for c in A:
            m, S, D = line_param(c)
            rest = [x for x in A if x != c]
            ld = lift.lift_data(m, S, D, 1, rest)
            out.append({'config': name, 'cells': cells_key(A), 'cell_line': list(c),
                        'equation': 'm + (%d)*S + (%d)*D' % c, 'r': ld['r'], 'B': ld['B'],
                        'genus': ld['genus'], 'kappa': ld.get('kappa')})
    print(json.dumps(out))


if __name__ == '__main__':
    main()
