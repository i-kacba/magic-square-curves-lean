"""Rational curves with no branch place (b = 0) in plane degree 4: the conic-frame systems
(REPORT.md, Lemma BC8).

If every kept cell form is a constant times a square on a rational plane quartic B, choose three
kept cells c1, c2, c3 whose lines are not concurrent (the frame) and put y_i = sqrt(l_ci) on a lift.
The lift is then a conic C' in the plane of (y1 : y2 : y3), and B is its image under the squaring
map (y1 : y2 : y3) -> (y1^2 : y2^2 : y3^2) = (l_c1 : l_c2 : l_c3).  Every other kept cell c has
l_c = sum_i alpha_ci l_ci, and l_c is a constant times a square on C' iff the diagonal conic
D_c = sum_i alpha_ci y_i^2 is bitangent to C' (or meets it in one point of contact four), i.e.

    D_c + mu_c C' = ell_c ell_c^T      (6 equations per cell; unknowns C', mu_c, ell_c).

Unknowns: the six entries of C' and (mu_c, ell_c) per non-frame cell.  Saturation: det C' != 0
(Rabinowitsch), and the ideals (c12, c13), (c12, c23), (c13, c23): if two off-diagonal entries
vanish, C' is invariant under a sign change and the squaring map is not birational on it (B a line
covered four times, or a conic covered twice).  The scale (C', mu) -> (s C', mu / s) is not fixed, so a non-empty answer has
Krull dimension >= 1.  No PGL_2 is left: the parameter is the conic itself.
"""
import re
from fractions import Fraction
from itertools import combinations

from arrangement import INDEX, det3, form
from systems import run_singular


def frame_cells(A):
    A = sorted(A)
    for tri in combinations(A, 3):
        if det3(*[form(c) for c in tri]) != 0:
            return list(tri)


def alphas(A, frame):
    """alpha[c] = (a1, a2, a3) with l_c = sum a_i l_frame_i (exact Fractions)."""
    M = [[Fraction(x) for x in form(c)] for c in frame]      # rows: frame forms
    # solve a^T M = form(c)
    import copy
    out = {}
    for c in sorted(A):
        if c in frame:
            continue
        # transpose system: M^T a = form(c)
        T = [[M[j][i] for j in range(3)] + [Fraction(form(c)[i])] for i in range(3)]
        n = 3
        for col in range(n):
            piv = next(r for r in range(col, n) if T[r][col] != 0)
            T[col], T[piv] = T[piv], T[col]
            T[col] = [x / T[col][col] for x in T[col]]
            for r in range(n):
                if r != col and T[r][col] != 0:
                    f = T[r][col]
                    T[r] = [x - f * y for x, y in zip(T[r], T[col])]
        out[c] = tuple(T[i][3] for i in range(3))
    return out


def pure_frame(A, masks):
    """Three non-concurrent kept cells lying in no mask (pure squares), or None."""
    pure = [c for c in sorted(A) if not any(c in m for m in masks)]
    for tri in combinations(pure, 3):
        if det3(*[form(c) for c in tri]) != 0:
            return list(tri)
    return None


class FrameSystem:
    """Degree-4 pattern system in the conic frame (Lemma BC8).  masks: list of masks (b <= 4); the
    frame consists of three non-concurrent cells in no mask.  Places are points P_j on C'."""

    def __init__(self, A, masks=()):
        self.A = sorted(A)
        self.masks = [frozenset(m) for m in masks]
        self.frame = pure_frame(self.A, self.masks)
        if self.frame is None:
            raise ValueError('no pure frame')
        self.alpha = alphas(self.A, self.frame)
        self.h = {c: [j for j, m in enumerate(self.masks) if c in m] for c in self.A}
        self.vars = ['c11', 'c12', 'c13', 'c22', 'c23', 'c33']
        for j in range(len(self.masks)):
            self.vars += ['p%d_%d' % (j, k) for k in (1, 2, 3)]
        for c in self.alpha:
            n = INDEX[c]
            hc = len(self.h[c])
            if hc == 0:
                self.vars += ['mu%d' % n] + ['u%d_%d' % (n, k) for k in (1, 2, 3)]
            elif hc == 2:
                self.vars += ['mu%d' % n] + ['v%d_%d' % (n, k) for k in (1, 2, 3)] + \
                             ['w%d_%d' % (n, k) for k in (1, 2, 3)]
            elif hc != 4:
                raise ValueError('degree 4 needs h in {0, 2, 4}')

    def Cq(self, y):
        """C'(y) for a list of three expressions."""
        C = {(1, 1): 'c11', (1, 2): 'c12', (1, 3): 'c13', (2, 2): 'c22', (2, 3): 'c23', (3, 3): 'c33'}
        terms = []
        for i in range(1, 4):
            for j in range(i, 4):
                f = '' if i == j else '2*'
                terms.append('%s%s*(%s)*(%s)' % (f, C[(i, j)], y[i - 1], y[j - 1]))
        return '+'.join(terms)

    def Dq(self, c, y):
        al = self.alpha[c]
        return '+'.join('(%s)*(%s)^2' % (al[i], y[i]) for i in range(3))

    def P(self, j):
        return ['p%d_%d' % (j, k) for k in (1, 2, 3)]

    def equations(self):
        C = {(1, 1): 'c11', (1, 2): 'c12', (1, 3): 'c13', (2, 2): 'c22', (2, 3): 'c23', (3, 3): 'c33'}
        eqs = []
        for j in range(len(self.masks)):
            eqs.append(self.Cq(self.P(j)))                       # P_j on C'
            for c in self.masks[j]:
                eqs.append(self.Dq(c, self.P(j)))                # c odd at P_j
        for c, al in self.alpha.items():
            n = INDEX[c]
            hc = len(self.h[c])
            if hc == 4:
                continue                                         # D_c through its four places
            for i in range(1, 4):
                for k in range(i, 4):
                    dik = '(%s)' % al[i - 1] if i == k else '0'
                    if hc == 0:
                        rhs = 'u%d_%d*u%d_%d' % (n, i, n, k)
                    else:
                        rhs = '(v%d_%d*w%d_%d+w%d_%d*v%d_%d)/2' % (n, i, n, k, n, i, n, k)
                    eqs.append('%s+mu%d*%s-%s' % (dik, n, C[(i, k)], rhs))
            if hc == 2:
                a, b = self.h[c]
                v = ['v%d_%d' % (n, k) for k in (1, 2, 3)]
                w = ['w%d_%d' % (n, k) for k in (1, 2, 3)]
                eqs.append('+'.join('%s*%s' % (x, y) for x, y in zip(v, self.P(a))))
                eqs.append('+'.join('%s*%s' % (x, y) for x, y in zip(w, self.P(b))))
                eqs.append(self.Cq(self.cross(v, w)))            # vertex of the line pair on C'
        return eqs

    @staticmethod
    def cross(v, w):
        return ['(%s*%s-%s*%s)' % (v[1], w[2], v[2], w[1]), '(%s*%s-%s*%s)' % (v[2], w[0], v[0], w[2]),
                '(%s*%s-%s*%s)' % (v[0], w[1], v[1], w[0])]

    def saturations(self):
        sats = ['ideal(c12,c13)', 'ideal(c12,c23)', 'ideal(c13,c23)']
        b = len(self.masks)
        for j in range(b):
            sats.append('ideal(%s)' % ','.join(self.P(j)))
        for j in range(b):
            for k in range(j + 1, b):
                sats.append('minor(matrix(ideal(%s,%s),2,3),2)' % (','.join(self.P(j)), ','.join(self.P(k))))
        for c in self.alpha:
            if len(self.h[c]) == 2:
                n = INDEX[c]
                v = ['v%d_%d' % (n, k) for k in (1, 2, 3)]
                w = ['w%d_%d' % (n, k) for k in (1, 2, 3)]
                sats.append('ideal(%s)' % ','.join(self.cross(v, w)))
        return sats

    def singular_script(self, char=0, extract=True):
        lines = ['option(redSB);', 'LIB "elim.lib";',
                 'ring R=%d,(T,%s),dp;' % (char, ','.join(self.vars)),
                 'ideal I=%s;' % ','.join(self.equations()),
                 'matrix CC[3][3]=c11,c12,c13,c12,c22,c23,c13,c23,c33;',
                 'I=I+ideal(1-T*det(CC));',
                 'I=std(I);']
        # the first three: at least two off-diagonal entries non-zero (C' not invariant under a sign
        # change of the y_i, i.e. the squaring map is birational on C'); then non-zero and pairwise
        # distinct places; a line pair (not a double line) for the cells in two masks
        for g in self.saturations():
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){I=sat(I,%s); I=std(I);}' % g)
        lines += ['int dd=dim(I);',
                  'if(size(I)==1 && deg(I[1])==0){print("RESULT unit");}',
                  'else{print("RESULT dim="+string(dd));}']
        if extract:
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){print("VARS="+varstr(basering)); '
                         'print("GENS_BEGIN"); int ii; for(ii=1;ii<=size(I);ii++){print(string(I[ii]));} '
                         'print("GENS_END");}')
        lines.append('quit;')
        return '\n'.join(lines) + '\n'


def solve(A, masks=(), char=0, timeout=300, extract=True):
    S = FrameSystem(A, masks)
    status, out, secs = run_singular(S.singular_script(char=char, extract=extract), timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char, 'formulation': 'frame',
           'frame': [list(c) for c in S.frame]}
    if status != 'ok':
        if status == 'error':
            res['error'] = out[-2000:]
        return res
    m = re.search(r'RESULT (\S+)', out)
    if m.group(1) == 'unit':
        res['result'] = 'unit'
    else:
        res['result'] = 'nonempty'
        res['krull_dim'] = int(m.group(1).split('=')[1])
        if extract:
            g = re.search(r'GENS_BEGIN\n(.*?)GENS_END', out, re.S)
            v = re.search(r'VARS=(\S+)', out)
            res['gens'] = g.group(1).split()
            res['vars'] = v.group(1).split(',')
    return res


if __name__ == '__main__':
    import json
    import sys
    from census_run import config_cells
    from arrangement import cells_key
    cc = config_cells()
    for name in sys.argv[1].split(','):
        r = solve(cc[name], ())
        print(json.dumps({'config': name, 'cells': cells_key(cc[name]), 'degree': 4, 'b': 0, **r}), flush=True)
