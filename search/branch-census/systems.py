"""Polynomial systems of the branch-pattern census and their exact solution in Singular.

For a kept cell set A, plane degree d and a pattern (e_1, ..., e_b) of masks
(patterns.py), put the branch places at t = oo, 0, 1, l (in this order; l only when b = 4)
on P^1 (affine coordinate t, u = 1).  The linear factor of the place at oo is u = 1 in the
affine chart, so it lowers the t-degree.  For every kept cell c:

    F_c = H_c * q_c^2,    H_c = prod_{j : c in e_j} L_j,   deg q_c = (d - h_c)/2,

with q_c a binary form with unknown coefficients (the square class constant is absorbed:
we work over an algebraically closed field).  When deg q_c = 0 we write F_c = s_c H_c with one
unknown s_c (= the square of the constant), which removes the sign symmetry of that cell.
The equations say that the F_c are the restrictions of the kept cell forms to one map
(m : S : D): for every relation sum_c r_c l_c = 0 of relation_basis(A),
sum_c r_c F_c = 0 identically in t (all d+1 coefficients).

Non-degeneracy (REPORT.md, Lemma BC3) is imposed by saturation:
  * l, l - 1 (b = 4)                                      [distinct branch places]
  * s_c (deg q_c = 0); q_c(P_j) for c not through the crossing pinned by e_j
                                                          [principal: one Rabinowitsch variable T]
  * the coefficient ideal of q_c for the remaining c       [q_c != 0, i.e. image not the line l_c]
  * at a singleton place {c}: the ideal of the values q_c'(P_j), c' != c  [P_j not a base point]
Equations implied by the system and added explicitly: q_c(P_j) = 0 for c through the pinned
crossing of e_j with c not in e_j.

The ideal is homogeneous in the q-coefficients and the s_c; the global scale is not fixed, so a
non-empty answer has Krull dimension >= 1 (in the presence of T, the dimension of the open cone).
"""
import os
from itertools import combinations
import re
import subprocess
import time

from arrangement import CELLS, INDEX, crossing_points, form, relation_basis

# Singular 4.4.1 (see tools/README.md).  Set SINGULAR to the executable; the default is the
# binary of the project's tool environment, called directly (the wrapper costs ~4 s per call).
SINGULAR = os.environ.get('SINGULAR', 'Singular')
POSITIONS = ('oo', '0', '1', 'l')


def on_line(c, p):
    return sum(x * y for x, y in zip(form(c), p)) == 0


class System:
    """Data of one pattern system (no Singular yet)."""

    def __init__(self, A, d, masks):
        self.A = sorted(A)
        self.d = d
        # canonical order of places: pinned masks first (larger first), then singletons
        self.masks = sorted([frozenset(m) for m in masks], key=lambda m: (-len(m), sorted(INDEX[c] for c in m)))
        self.b = len(self.masks)
        pts = crossing_points(self.A)
        self.pin = []
        for m in self.masks:
            if len(m) >= 2:
                p = [q for q, s in pts.items() if m <= s]
                assert len(p) == 1
                self.pin.append(p[0])
            else:
                self.pin.append(None)
        self.h = {c: sum(c in m for m in self.masks) for c in self.A}
        self.e = {c: (d - self.h[c]) // 2 for c in self.A}
        assert all((d - self.h[c]) % 2 == 0 and self.e[c] >= 0 for c in self.A)
        self.vars = []
        if self.b == 4:
            self.vars.append('l')
        self.coef = {}
        for c in self.A:
            n = INDEX[c]
            if self.e[c] == 0:
                self.coef[c] = ['s%d' % n]
            else:
                self.coef[c] = ['a%d_%d' % (n, k) for k in range(self.e[c] + 1)]
            self.vars.extend(self.coef[c])

    # -- binary forms as Singular expressions in t (u = 1) -------------------------------
    def L(self, j):
        return ('1', 't', '(t-1)', '(t-l)')[j]

    def q(self, c):
        e = self.e[c]
        if e == 0:
            return None
        return '(' + '+'.join('%s*t^%d' % (a, e - k) if e - k else a
                              for k, a in enumerate(self.coef[c])) + ')'

    def F(self, c):
        H = '*'.join(self.L(j) for j, m in enumerate(self.masks) if c in m) or '1'
        if self.e[c] == 0:
            return '%s*%s' % (self.coef[c][0], H)
        return '%s*%s^2' % (H, self.q(c))

    def value(self, c, j):
        """q_c evaluated at place j (homogeneous value; s_c when deg q_c = 0)."""
        co = self.coef[c]
        e = self.e[c]
        if e == 0:
            return co[0]
        pos = POSITIONS[j]
        if pos == 'oo':
            return co[0]
        if pos == '0':
            return co[-1]
        if pos == '1':
            return '(' + '+'.join(co) + ')'
        return '(' + '+'.join('%s*l^%d' % (a, e - k) if e - k else a for k, a in enumerate(co)) + ')'

    # -- conditions ----------------------------------------------------------------------
    def conditions(self):
        principal = []
        implied = []
        ideal_sats = []
        if self.b == 4:
            principal += ['l', '(l-1)']
        covered = set()
        for c in self.A:
            if self.e[c] == 0:
                principal.append(self.coef[c][0])
                covered.add(c)
        for j, m in enumerate(self.masks):
            p = self.pin[j]
            if p is None:
                continue
            for c in self.A:
                if c in m:
                    continue
                if on_line(c, p):
                    implied.append(self.value(c, j))
                else:
                    if self.e[c] > 0:
                        principal.append(self.value(c, j))
                        covered.add(c)
        for c in self.A:
            if c not in covered:
                ideal_sats.append(('q%d!=0' % INDEX[c], list(self.coef[c])))
        for j, m in enumerate(self.masks):
            if self.pin[j] is not None:
                continue
            (c0,) = tuple(m)
            others = [c for c in self.A if c != c0]
            if any(self.e[c] == 0 for c in others):
                continue          # some F_c' is a nonzero constant times H_c', nonzero at P_j
            ideal_sats.append(('base@%s' % POSITIONS[j], [self.value(c, j) for c in others]))
        return principal, implied, ideal_sats

    def relations(self):
        out = []
        for rel in relation_basis(self.A):
            terms = []
            for c, r in sorted(rel.items()):
                terms.append('(%d)*%s' % (r, self.F(c)))
            out.append('+'.join(terms))
        return out

    def singular_script(self, char=0, extract=False):
        principal, implied, ideal_sats = self.conditions()
        allvars = ['t', 'T'] + self.vars
        lines = ['option(redSB);', 'LIB "elim.lib";', 'LIB "primdec.lib";',
                 'ring R0=%d,(%s),dp;' % (char, ','.join(allvars)),
                 'ideal E;', 'int i;', 'matrix C;', 'poly G;']
        for k, g in enumerate(self.relations()):
            lines.append('G=%s;' % g)
            lines.append('C=coeffs(G,t);')
            lines.append('for(i=1;i<=nrows(C);i++){E=E+C[i,1];}')
        lines.append('ring R=%d,(%s),dp;' % (char, ','.join(['T'] + self.vars)))
        lines.append('ideal E=imap(R0,E);')
        lines.append('ideal I=E;')
        if implied:
            lines.append('I=I+ideal(%s);' % ','.join(implied))
        prod = '*'.join(principal) if principal else '1'
        lines.append('I=I+ideal(1-T*%s);' % prod)
        lines.append('I=std(I);')
        lines.append('if(size(I)==1 && deg(I[1])==0){print("STAGE principal UNIT");}')
        for name, gens in ideal_sats:
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){I=sat(I,ideal(%s)); I=std(I);}' % ','.join(gens))
        lines.append('int dd=dim(I);')
        lines.append('if(size(I)==1 && deg(I[1])==0){print("RESULT unit");}')
        lines.append('else{print("RESULT dim="+string(dd)); if(dd==0){print("VDIM="+string(vdim(I)));}}')
        if extract:
            lines += self.decomposition_lines(char)
        lines.append('quit;')
        return '\n'.join(lines) + '\n'

    def decomposition_lines(self, char):
        """Minimal associated primes of the saturated ideal I, each with its Krull dimension and
        a test whether it is a base-point family (all q_c share a root at a non-branch place)."""
        allpos = all(self.e[c] >= 1 for c in self.A)
        out = ['if(!(size(I)==1 && deg(I[1])==0)){',
               'ring Rz=%d,(%s,z),dp;' % (char, ','.join(['T'] + self.vars)),
               'ideal I=imap(R,I);',
               'list L=minAssGTZ(I);',
               'int k; ideal P; ideal J; int dp; int dj;',
               'for(k=1;k<=size(L);k++){',
               '  P=std(L[k]); dp=dim(P)-1;',
               '  print("PRIME "+string(k)+" dim="+string(dp)+" deg="+string(mult(P)));']
        if allpos:
            qz = []
            for c in self.A:
                co = self.coef[c]
                e = self.e[c]
                qz.append('+'.join('%s*z^%d' % (a, e - kk) if e - kk else a for kk, a in enumerate(co)))
            out += ['  J=std(P+ideal(%s)); dj=dim(J);' % ','.join(qz),
                    '  if(dj==dp){print("BASEPOINT_FAMILY "+string(k));}']
            if self.b == 0:
                out += ['  J=std(P+ideal(%s));' % ','.join(self.coef[c][0] for c in self.A),
                        '  if(dim(J)==dp+1){print("BASEPOINT_INFINITY "+string(k));}']
        out += ['  print("GENS_BEGIN"); print(L[k]); print("GENS_END");',
                '}', '}']
        return out


class PlaneSystem(System):
    """The same pattern system in plane-coefficient form.

    Unknowns: the coefficients m_k, S_k, D_k (k = 0..d) of the map t -> (m : S : D), the
    branch position l (b = 4), and q-coefficients only for cells with deg q_c = 2.
    For each kept cell, F_c = l_c(m, S, D) must be divisible by H_c (linear equations: the
    remainder of the division by the monic affine factors, and the vanishing of the t^d
    coefficient when the place at oo is in the mask), and the quotient G_c, a binary form of
    degree 2 e_c, must be a square up to a constant: nothing for e_c = 0, its discriminant
    for e_c = 1, and G_c = q_c^2 for e_c = 2.  Saturations as in System, written in F_c."""

    # Ideal of the binary quartics g4 t^4 + ... + g0 that are squares of binary quadratics
    # (elimination of a, b, c from g = (a t^2 + b t + c)^2; the image of this finite map is closed).
    SQUARE_QUARTIC = ['g3^3-4*g2*g3*g4+8*g1*g4^2', 'g2*g3^2-4*g2^2*g4+2*g1*g3*g4+16*g0*g4^2',
                      'g1*g3^2-4*g1*g2*g4+8*g0*g3*g4', 'g0*g3^2-g1^2*g4',
                      'g1^2*g3-4*g0*g2*g3+8*g0*g1*g4', 'g1^2*g2-4*g0*g2^2+2*g0*g1*g3+16*g0^2*g4',
                      'g1^3-4*g0*g1*g2+8*g0^2*g3']

    def __init__(self, A, d, masks, chart=None, square='ideal', origin=False):
        System.__init__(self, A, d, masks)
        self.chart = list(chart or [])          # [(cell, place index)]: F_cell vanishes there
        self.square = square                    # 'ideal': 7 cubics; 'roots': G_c = q_c^2
        # origin: one parameter value maps to P0 = (1 : 0 : 0).  P0 lies on no cell line, so that
        # value is not a branch place; PGL_2 puts it at t = oo (S_d = D_d = 0, m_d = 1, which also fixes
        # the scale) and the branch places at 0, 1, l, k (l for b >= 3, k for b = 4).
        self.origin = origin
        self.pos = ('0', '1', 'l', 'k') if origin else POSITIONS
        self.vars = []
        if self.b == 4 and not origin:
            self.vars.append('l')
        self.vars += ['m%d' % k for k in range(d + 1)] + ['S%d' % k for k in range(d + 1)] + \
                     ['D%d' % k for k in range(d + 1)]
        self.coef = {}
        for c in self.A:
            if self.e[c] == 2 and self.square == 'roots':
                self.coef[c] = ['a%d_%d' % (INDEX[c], k) for k in range(3)]
                self.vars += self.coef[c]
            elif self.e[c] > 2:
                raise NotImplementedError('deg q_c > 2')
        if origin:
            self.vars += [v for v in ('l', 'k') if v in self.pos[:self.b] and v]

    def poly(self, name):
        return '(' + '+'.join('%s%d*t^%d' % (name, k, k) for k in range(self.d + 1)) + ')'

    def Fexpr(self, c):
        i, j = c
        return '(%s+(%d)*%s+(%d)*%s)' % (self.poly('m'), i, self.poly('S'), j, self.poly('D'))

    def Fcoef(self, c, k):
        i, j = c
        return '(m%d+(%d)*S%d+(%d)*D%d)' % (k, i, k, j, k)

    def Fvalue(self, c, j):
        pos = self.pos[j]
        if pos == 'oo':
            return self.Fcoef(c, self.d)
        if pos == '0':
            return self.Fcoef(c, 0)
        if pos == '1':
            return '(' + '+'.join(self.Fcoef(c, k) for k in range(self.d + 1)) + ')'
        return '(' + '+'.join('%s*%s^%d' % (self.Fcoef(c, k), pos, k) if k else self.Fcoef(c, k)
                              for k in range(self.d + 1)) + ')'

    def data(self):
        """(setup lines in ring R0 building ideal E, principal nonzero list, ideal saturations)."""
        d = self.d
        lines = []
        if self.origin:
            principal = {3: ['l', '(l-1)'], 4: ['l', '(l-1)', 'k', '(k-1)', '(k-l)']}.get(self.b, [])
        else:
            principal = ['l', '(l-1)'] if self.b == 4 else []
        implied = []
        ideal_sats = []
        for c in self.A:
            facs = []
            for j, m in enumerate(self.masks):
                if c in m and self.pos[j] != 'oo':
                    facs.append({'0': 't', '1': '(t-1)', 'l': '(t-l)', 'k': '(t-k)'}[self.pos[j]])
            atinf = any(c in m and self.pos[j] == 'oo' for j, m in enumerate(self.masks))
            lines.append('F=%s;' % self.Fexpr(c))
            if atinf:
                lines.append('E=E+%s;' % self.Fcoef(c, d))
            lines.append('H=%s;' % ('*'.join(facs) or '1'))
            lines.append('Ld=division(F,H); G=Ld[1][1,1]; Rr=Ld[2][1];')
            lines.append('C=coeffs(Rr,t); for(i=1;i<=nrows(C);i++){E=E+C[i,1];}')
            e = self.e[c]
            if e == 1:
                # coefficients of t^0, t^1, t^2 are C[1..3,1] (adding t^3 forces four rows)
                lines.append('C=coeffs(G+t^3,t);')
                lines.append('E=E+(C[2,1]^2-4*C[1,1]*C[3,1]);')
            elif e == 2 and self.square == 'roots':
                a0, a1, a2 = self.coef[c]
                lines.append('G=G-(%s*t^2+%s*t+%s)^2;' % (a0, a1, a2))
                lines.append('C=coeffs(G,t); for(i=1;i<=nrows(C);i++){E=E+C[i,1];}')
            elif e == 2:
                # G is a binary quartic (t-degree <= 4): the seven cubics of SQUARE_QUARTIC in
                # g0..g4 = C[1..5,1] (adding t^5 forces six rows)
                lines.append('C=coeffs(G+t^5,t);')
                sub = {'g%d' % k: '(C[%d,1])' % (k + 1) for k in range(5)}
                for eq in self.SQUARE_QUARTIC:
                    for k in range(4, -1, -1):
                        eq = eq.replace('g%d' % k, sub['g%d' % k])
                    lines.append('E=E+(%s);' % eq)
        for j, m in enumerate(self.masks):
            p = self.pin[j]
            if p is None:
                continue
            first = None
            for c in self.A:
                if c in m:
                    continue
                if on_line(c, p):
                    implied.append(self.Fvalue(c, j))
                elif first is None:
                    first = c
            principal.append(self.Fvalue(first, j))          # P_j is not a base point
        if implied:
            lines.append('E=E+ideal(%s);' % ','.join(implied))
        for c, j in self.chart:
            lines.append('E=E+ideal(%s);' % self.Fvalue(c, j))
        if self.origin:
            # the value at t = oo is P0 = (1 : 0 : 0), with the scale m_d = 1
            lines.append('E=E+ideal(S%d,D%d,m%d-1);' % (d, d, d))
        # the image is not contained in a line.  The image contains the pinned crossings (and P0 for
        # origin systems): if three of these points are not collinear nothing is needed; if they all
        # lie on one known line L, it suffices that L(m, S, D) is not identically zero (an ideal of
        # linear forms); otherwise some 3x3 minor of the coefficient matrix must be non-zero.
        if d >= 2:
            known = sorted({p for p in self.pin if p is not None} | ({(1, 0, 0)} if self.origin else set()))
            from arrangement import det3, cross, primitive
            lines.append('matrix MM[3][%d]=%s;' % (d + 1, ','.join(
                ['m%d' % k for k in range(d + 1)] + ['S%d' % k for k in range(d + 1)] + ['D%d' % k for k in range(d + 1)])))
            if any(det3(*tri) != 0 for tri in combinations(known, 3)):
                pass
            elif len(known) >= 2:
                L = primitive(cross(known[0], known[1]))
                ideal_sats.append('ideal(%s)' % ','.join(
                    '(%d)*m%d+(%d)*S%d+(%d)*D%d' % (L[0], k, L[1], k, L[2], k) for k in range(d + 1)))
            else:
                ideal_sats.append('minor(MM,3)')
        else:
            for c in self.A:
                ideal_sats.append('ideal(%s)' % ','.join(self.Fcoef(c, k) for k in range(d + 1)))
        for j, m in enumerate(self.masks):
            if self.pin[j] is None:
                ideal_sats.append('ideal(%s)' % ','.join(self.coordvalue(name, j) for name in 'mSD'))
        return lines, principal, ideal_sats

    def coordvalue(self, name, j):
        """Value at place j of the coordinate polynomial `name` in {m, S, D}."""
        pos = self.pos[j]
        d = self.d
        if pos == 'oo':
            return '%s%d' % (name, d)
        if pos == '0':
            return '%s0' % name
        if pos == '1':
            return '(' + '+'.join('%s%d' % (name, k) for k in range(d + 1)) + ')'
        return '(' + '+'.join('%s%d*%s^%d' % (name, k, pos, k) if k else '%s0' % name for k in range(d + 1)) + ')'

    def pinned_normalisation(self):
        """For strategy 'pin': linear equations putting the value of (m, S, D) at a pinned place
        equal to u_j * p_j (u_j a new unknown, required non-zero), with u = 1 at the place oo when it
        is pinned (this fixes the scale).  Returns (new variables, equations, principal factors
        replacing those of the pinned places at oo, 0, 1, scale_fixed)."""
        newvars, eqs, prin = [], [], []
        fixed = False
        for j, m in enumerate(self.masks):
            p = self.pin[j]
            if p is None or self.pos[j] in ('l', 'k'):
                continue
            if self.pos[j] == 'oo':
                u = '1'
                fixed = True
            else:
                u = 'u%d' % j
                newvars.append(u)
                prin.append(u)
            for name, pk in zip('mSD', p):
                eqs.append('%s-(%d)*%s' % (self.coordvalue(name, j), pk, u))
        return newvars, eqs, prin, fixed or self.origin

    def singular_script(self, char=0, extract=False, strategy='seq'):
        lines0, principal, ideal_sats = self.data()
        ringvars = ['T'] + self.vars
        if strategy == 'pin':
            newvars, eqs, prin, fixed = self.pinned_normalisation()
            # drop the principal factors of the pinned places at oo, 0, 1 (they are the last
            # len(pinned) entries of `principal`, one per pinned place, in place order)
            pinned_places = [j for j, m in enumerate(self.masks) if self.pin[j] is not None]
            base = principal[:len(principal) - len(pinned_places)]
            tail = principal[len(principal) - len(pinned_places):]
            principal = base + [f for j, f in zip(pinned_places, tail) if self.pos[j] in ('l', 'k')] + prin
            ringvars = ['T'] + [v for v in self.vars if v not in ('l', 'k')] + newvars + \
                [v for v in ('l', 'k') if v in self.vars]
            self.scale_fixed = fixed
        lines = ['option(redSB);', 'LIB "elim.lib";',
                 'ring R0=%d,(t,%s),(lp(1),dp(%d));' % (char, ','.join(ringvars), len(ringvars)),
                 'ideal E;', 'int i;', 'matrix C;', 'poly F; poly H; poly G; list Ld; poly Rr;']
        lines += lines0
        if strategy == 'pin' and eqs:
            lines.append('E=E+ideal(%s);' % ','.join(eqs))
        lines.append('ring R=%d,(%s),dp;' % (char, ','.join(ringvars)))
        lines.append('ideal I=imap(R0,E);')
        lines += [x.replace('matrix MM', 'matrix MM') for x in lines0 if x.startswith('matrix MM')]
        if strategy in ('rab', 'pin'):
            prod = '*'.join(principal) if principal else '1'
            lines.append('I=I+ideal(1-T*%s);' % prod)
            lines.append('I=std(I);')
        else:
            lines.append('I=I+ideal(T);')
            lines.append('I=std(I);')
            for f in principal:
                lines.append('if(!(size(I)==1 && deg(I[1])==0)){I=sat(I,ideal(%s)); I=std(I);}' % f)
        for gens in ideal_sats:
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){I=sat(I,%s); I=std(I);}' % gens)
        lines.append('int dd=dim(I);')
        lines.append('if(size(I)==1 && deg(I[1])==0){print("RESULT unit");}')
        lines.append('else{print("RESULT dim="+string(dd));}')
        if extract:
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){print("VARS="+varstr(basering)); '
                         'print("GENS_BEGIN"); int ii; for(ii=1;ii<=size(I);ii++){print(string(I[ii]));} '
                         'print("GENS_END");}')
        lines.append('quit;')
        return '\n'.join(lines) + '\n'


def run_singular(script, timeout=60, memory_kb=2000000):
    """Run a Singular script with nice, a time limit and a memory cap; return (status, stdout, secs)."""
    t0 = time.monotonic()
    cmd = ['bash', '-c', 'ulimit -v %d; exec nice -n 19 timeout %d "%s" -q --no-rc' % (memory_kb, timeout, SINGULAR)]
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    try:
        r = subprocess.run(cmd, input=script, text=True, capture_output=True, timeout=timeout + 30, env=env)
    except subprocess.TimeoutExpired:
        return 'timeout', '', time.monotonic() - t0
    secs = time.monotonic() - t0
    if r.returncode == 124:
        return 'timeout', r.stdout, secs
    if r.returncode != 0 or '? error' in r.stdout or '? ' in r.stdout or r.stderr.strip():
        return 'error', r.stdout + r.stderr, secs
    return 'ok', r.stdout, secs


def chart_key(chart):
    """Stable key of a chart (None for systems without charts)."""
    import json
    return None if not chart else json.dumps(chart, sort_keys=True)


def charts(A, masks):
    """Charts removing the residual PGL_2 for b = 0 and b = 2 (REPORT.md, Lemma BC3'): lists of
    (cell, place index) where F_cell must vanish; place indices 0, 1, 2 are t = oo, 0, 1."""
    A = sorted(A)
    b = len(masks)
    if b == 2:
        e = set(masks[0])
        return [[(c, 2)] for c in A if c not in e]
    if b == 0:
        a = A[0]
        out = []
        for c2 in A[1:4]:
            for c3 in A:
                if c3 not in (a, c2):
                    out.append([(a, 0), (c2, 1), (c3, 2)])
        return out
    return [None]


def solve(A, d, masks, char=0, timeout=60, extract=False, formulation='root', strategy='seq', chart=None,
          square='ideal', origin=False):
    S = (PlaneSystem(A, d, masks, chart=chart, square=square, origin=origin) if formulation == 'plane'
         else System(A, d, masks))
    script = (S.singular_script(char=char, extract=extract, strategy=strategy) if formulation == 'plane'
              else S.singular_script(char=char, extract=extract))
    status, out, secs = run_singular(script, timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char, 'nvars': len(S.vars)}
    if getattr(S, 'scale_fixed', False):
        res['scale_fixed'] = True
    if status != 'ok':
        if status == 'error':
            res['error'] = out[-2000:]
        return res, S, out
    m = re.search(r'RESULT (\S+)', out)
    if not m:
        res['status'] = 'error'
        res['error'] = out[-2000:]
        return res, S, out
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
    return res, S, out
