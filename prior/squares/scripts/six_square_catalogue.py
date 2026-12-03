"""Print the catalogue of six-square boards of the earlier squares attack.

The catalogue is rebuilt exactly by `double_seed.catalogue()`: 46 dihedral orbits from
the pencil of lines through Bremner's point (`bremner_pencil.py`) and 52 from the conics
tangent to four cell lines through Bremner's point (`tangent_conic.py`).

Each orbit is printed in our coordinates (m:S:D) = (1 : S : D) with the centre
normalised to 1 (representative with 0 <= S <= D), followed by the cells (i, j) whose
value 1 + iS + jD is a rational square (the centre (0, 0) is always one of them).

Run from the repository root:  .venv/bin/python -B prior/squares/scripts/six_square_catalogue.py
Exact rational arithmetic throughout.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
import double_seed as ds
from center_first import square_q

GRID = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]


def squares(S, D):
    return [(i, j) for i, j in GRID if square_q(1 + i * S + j * D)]


def main():
    with redirect_stdout(StringIO()):
        seeds = ds.catalogue()
    bremner = (Q(41496, 180625), Q(138600, 180625))
    rows = [(bremner, 'bremner')] + seeds
    print('source  S  D  square_cells  count')
    for (S, D), source in rows:
        S, D = sorted((abs(S), abs(D)))
        sq = squares(S, D)
        print(source, S, D, ' '.join(f'({i},{j})' for i, j in sq), len(sq))
    counts = {}
    for (S, D), source in rows:
        n = len(squares(*sorted((abs(S), abs(D)))))
        counts[(source, n)] = counts.get((source, n), 0) + 1
    print('SUMMARY', dict(sorted(counts.items())))


if __name__ == '__main__':
    main()
