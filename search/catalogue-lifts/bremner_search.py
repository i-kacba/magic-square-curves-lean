"""Point search on the genus-5 lifts of the conics through Bremner's point (bremner_conics.json):
all parameters (t : u), primitive, |t|, u <= H, at which the seven cells of A_B are squares up to a
common factor; each hit is checked as a board.  Exact integers.
Run: .venv/bin/python -B search/catalogue-lifts/bremner_search.py H [max_genus]
"""
import json
import os
import sys
import time

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ratcurves as rc  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    H = int(sys.argv[1])
    gmax = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    d = json.load(open(os.path.join(HERE, 'bremner_conics.json')))
    A_B = [tuple(c) for c in d['A_B']]
    out = []
    for c in d['conics']:
        if c['genus'] > gmax:
            continue
        t0 = time.time()
        param = tuple(sp.sympify(p, locals={'t': rc.t, 'u': rc.u}) for p in c['param'])
        info = rc.lift(param, A_B, quotients=False)
        pts = rc.search_lift(info, H)
        boards = [rc.check_board(param, tu, A_B) for tu in pts]
        out.append({'conic': c['conic'], 'genus': info['genus'], 'search_height': H,
                    'points': pts, 'boards': boards})
        print(c['conic'], 'genus', info['genus'], 'points', pts,
              [(b['mSD'], b['nonzero'], b['distinct'], b['cells_in_that_class']) for b in boards],
              '%.0f s' % (time.time() - t0), flush=True)
        json.dump({'A_B': A_B, 'search_height': H, 'conics': out},
                  open(os.path.join(HERE, 'bremner_search.json'), 'w'), indent=1, default=str)


if __name__ == '__main__':
    main()
