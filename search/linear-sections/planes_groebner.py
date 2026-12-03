"""Independent check of Theorem LS-plane (the plane case) by Groebner bases, without using its proof.

For a cell set A and a non-collinear triple B of A, every plane L in P^6 on which x_B are coordinates is
the graph x_c = ell_c(y) (c not in B) of four linear forms in y = x_B. X_A meets L in a conic iff the four
restricted quadrics span a line, i.e. iff there are nu_c != 0 with
      nu_c (ell_c^2 - Q_c(y)) = (ell_c0^2 - Q_c0(y))      for all c != c0,
where l_c = sum_k a_ck l_{b_k} and Q_c = sum_k a_ck y_k^2 (the relation lam = e_c - sum a_ck e_bk).
(nu_c = 0 is impossible: ell_c^2 would equal Q_c, a diagonal form of rank >= 2.)
Singular computes the number of solutions over Q-bar (vdim of the radical, Rabinowitsch variable for
prod nu_c != 0). The theory predicts that number from the explicit list of Theorem LS-plane:
  32 for each six-tangent conic with free cell d in B, plus, for each plane line with N = 3 whose zero
  classes B meets once each (and no cell of B vanishing), 2^(#non-vanishing cells - 3) components.
Run:  .venv/bin/python search/linear-sections/planes_groebner.py [config ...]
(calls Singular through the tools wrapper given by $SINGULAR; each system takes seconds).
"""
import itertools
import json
import os
import subprocess
import sys
import tempfile

import sympy as sp

from ls_common import CELLS, form, express, collinear, load_configs, HERE
from planes import six_tangent_conics, lines_through_crossings, line_classes

SINGULAR = os.environ.get('SINGULAR', 'Singular')
CONFIGS = load_configs()
TCON = six_tangent_conics()
LINES = lines_through_crossings()


def predicted(A, B):
    n = 0
    for A6, eq in TCON:
        if set(A6) <= set(A):
            d = [c for c in A if c not in A6]
            if len(d) == 1 and d[0] in B:
                n += 32
    for L in LINES:
        classes, vanish, restr, _ = line_classes(L, A)
        if len(classes) != 3 or len(vanish) > 1:
            continue
        if any(b in vanish for b in B):
            continue
        hit = [sum(1 for b in B if b in cl) for cl in classes]
        if hit == [1, 1, 1]:
            n += 2 ** (len(A) - len(vanish) - 3)
    return n


def singular_count(A, B):
    others = [c for c in A if c not in B]
    y = sp.symbols('y1:4')
    P = sp.symbols('p1:%d' % (3 * len(others) + 1))
    NU = sp.symbols('n1:%d' % (len(others) + 1))
    z = sp.Symbol('z')
    ell = {c: sum(P[3 * k + i] * y[i] for i in range(3)) for k, c in enumerate(others)}
    Q = {}
    for c in others:
        a = express(c, B)
        Q[c] = sum(a[k] * y[k] ** 2 for k in range(3))
    eqs = []
    c0 = others[0]
    F0 = sp.expand(ell[c0] ** 2 - Q[c0])
    for k, c in enumerate(others[1:], start=1):
        Fc = sp.expand(NU[k] * (ell[c] ** 2 - Q[c]) - F0)
        poly = sp.Poly(Fc, *y)
        eqs += [sp.expand(cf) for cf in poly.coeffs()]
    eqs.append(sp.expand(z * sp.prod(NU[1:]) - 1))
    eqs.append(NU[0] - 1)
    varnames = [str(v) for v in P] + [str(v) for v in NU] + ['z']
    def ps(e):
        e = sp.expand(e * sp.ilcm(*[sp.fraction(cf)[1] for cf in sp.Poly(e, *(list(P) + list(NU) + [z])).coeffs()]))
        return str(e).replace('**', '^')
    script = 'option(redSB);\nring R = 0, (%s), dp;\nideal I = %s;\n' % (','.join(varnames), ',\n'.join(ps(e) for e in eqs))
    script += 'LIB "primdec.lib";\nideal J = std(I);\nint d = dim(J);\nprint(d);\n'
    script += 'if (d == 0) { print(vdim(J)); ideal Rd = std(radical(J)); print(vdim(Rd)); } else { print(-1); print(-1); }\nquit;\n'
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as fh:
        fh.write(script)
        fn = fh.name
    try:
        r = subprocess.run([SINGULAR, '-q', fn], capture_output=True, text=True, timeout=1500)
    finally:
        os.unlink(fn)
    vals = [int(x) for x in r.stdout.split()[:3]]
    return vals


def main():
    """Resumable: results are appended one per line to planes_groebner_<configs>.jsonl; finished systems are
    skipped on a rerun (batches of at most 30 minutes on the remote machine)."""
    names = sys.argv[1:] or [n for n in sorted(CONFIGS) if len(CONFIGS[n]) == 7]
    fn = os.path.join(HERE, 'planes_groebner_%s.jsonl' % '_'.join(names))
    done = set()
    if os.path.exists(fn):
        for line in open(fn):
            r = json.loads(line)
            done.add((r['config'], tuple(tuple(b) for b in r['B'])))
    for name in names:
        A = CONFIGS[name]
        for B in itertools.combinations(A, 3):
            if collinear(B) or (name, B) in done:
                continue
            pred = predicted(A, B)
            dim, vd, vdrad = singular_count(A, B)
            ok = (dim == 0 and vdrad == pred) or (dim == -1 and pred == 0)
            r = {'config': name, 'B': [list(b) for b in B], 'dim': dim, 'vdim': vd, 'solutions': vdrad,
                 'predicted': pred, 'agree': ok}
            with open(fn, 'a') as fh:
                fh.write(json.dumps(r) + '\n')
            print(name, B, 'dim', dim, 'vdim', vd, 'solutions', vdrad, 'predicted', pred, 'OK' if ok else 'MISMATCH',
                  flush=True)


if __name__ == '__main__':
    main()
