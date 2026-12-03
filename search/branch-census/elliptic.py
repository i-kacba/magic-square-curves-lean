"""Plane quartics with elliptic normalisation and unramified lifts (REPORT.md, Theorem BC5).

Model.  E : y^2 = f = x0*x1*(x1 - x0)*(x1 - nu*x0), nu != 0, 1 (roots oo, 0, 1, nu of x = x1/x0).
L = O_E(2) (pull-back of O(2) by x), H^0(L) = <x0^2, x0*x1, x1^2, y>; a section is a vector
(alpha, beta, gamma, delta) = alpha x0^2 + beta x0 x1 + gamma x1^2 + delta y.
The sections whose divisor is twice an effective divisor are the squares of sections of the four
square roots M_0 = x^*O(1), M_tau = M_0 + tau (tau in E[2] - 0) of L:
    type 0:     (a x0 + b x1)^2
    type tau:   p^2 g_tau + 2 p r y + r^2 h_tau,   g_tau h_tau = f,
with the pairings  tau=1: g = x0 x1,        h = (x1 - x0)(x1 - nu x0)
                   tau=2: g = x0 (x1 - x0), h = x1 (x1 - nu x0)
                   tau=3: g = x0 (x1 - nu x0), h = x1 (x1 - x0).
A plane quartic B with normalisation E and all kept cell restrictions of even divisor is a map
E -> P^2 by three sections (m, S, D) of L with l_c(m, S, D) = sigma_c of type tau_c for c in A.
Unknowns: nu and a pair (p_c, r_c) per kept cell (square constants absorbed over Qbar);
equations: sum_c r_c sigma_c = 0 (4 coordinates) for every relation of relation_basis(A);
saturation by nu, nu - 1 and the 3x3 minors of the coefficient matrix of three independent
kept sections (image not in a line).  Base points cannot occur (REPORT.md), non-birational maps
(W = Sym^2 H^0(M_tau)) are removed after solving.
Type assignments: WLOG tau = 0 for the first kept cell (choose M_0 := M_{c0}); the others are
taken up to the S_3 relabelling of the three non-zero types (permutations of the roots), and
every type class has at most two cells (see assignments()).
"""
from itertools import product

from arrangement import INDEX, form, relation_basis
from systems import run_singular
import re


def g_h(tau):
    # as Singular expressions in x0, x1 (nu = n)
    return {1: ('x0*x1', '(x1-x0)*(x1-n*x0)'),
            2: ('x0*(x1-x0)', 'x1*(x1-n*x0)'),
            3: ('x0*(x1-n*x0)', 'x1*(x1-x0)')}[tau]


def assignments(A):
    """Type tuples (in sorted cell order of A) with first entry 0, canonical under S_3 on the
    labels {1,2,3}, such that every type class has at most two cells.  (W and Sym^2 H^0(M_tau) are
    3-dimensional in the 4-dimensional H^0(L) and distinct, since equality would make the map factor
    through a double cover of a conic; so they meet in a plane, i.e. a line of P(Sym^2 H^0(M_tau)),
    which meets the conic of squares in at most two points.  REPORT.md, Theorem BC4.)"""
    from itertools import permutations
    from arrangement import det3
    A = sorted(A)
    k = len(A)
    seen = set()
    out = []
    for rest in product(range(4), repeat=k - 1):
        t = (0,) + rest
        ok = True
        for tau in range(4):
            cls = [form(c) for c, x in zip(A, t) if x == tau]
            if len(cls) > 2:
                ok = False
                break
        if not ok:
            continue
        key = min(tuple(0 if x == 0 else perm[x - 1] for x in t) for perm in permutations((1, 2, 3)))
        if key in seen:
            continue
        seen.add(key)
        out.append(key)
    return out


class EllipticSystem:
    def __init__(self, A, types):
        self.A = sorted(A)
        self.types = dict(zip(self.A, types))
        self.vars = ['n']
        for c in self.A:
            n = INDEX[c]
            self.vars += ['p%d' % n, 'r%d' % n]

    def section(self, c):
        n = INDEX[c]
        p, r = 'p%d' % n, 'r%d' % n
        tau = self.types[c]
        if tau == 0:
            return '(%s*x0+%s*x1)^2' % (p, r)
        g, h = g_h(tau)
        return '(%s^2*%s+%s^2*%s+2*%s*%s*y)' % (p, g, r, h, p, r)

    def basis_cells(self):
        from itertools import combinations
        from arrangement import det3
        for tri in combinations(self.A, 3):
            if det3(*[form(c) for c in tri]):
                return tri

    def singular_script(self, char=0, extract=False, chart=None):
        """chart None: saturate by the ideal of 3x3 minors.  chart i (1..4): instead require the
        i-th minor to be non-zero (Rabinowitsch); the four charts together cover rank W = 3."""
        lines = ['option(redSB);', 'LIB "elim.lib";',
                 'ring R0=%d,(x0,x1,y,%s),(dp(3),dp(%d));' % (char, ','.join(self.vars), len(self.vars)),
                 'ideal E; int i; matrix C; poly G; matrix MM[3][4];']
        for rel in relation_basis(self.A):
            lines.append('G=%s;' % '+'.join('(%d)*%s' % (r, self.section(c)) for c, r in sorted(rel.items())))
            lines.append('C=coef(G,x0*x1*y); for(i=1;i<=ncols(C);i++){E=E+C[2,i];}')
        # coefficient vectors (x0^2, x0 x1, x1^2, y) of three independent kept sections
        for row, c in enumerate(self.basis_cells(), start=1):
            lines.append('G=%s; C=coef(G,x0*x1*y);' % self.section(c))
            for col, mon in enumerate(('x0^2', 'x0*x1', 'x1^2', 'y'), start=1):
                lines.append('for(i=1;i<=ncols(C);i++){if(C[1,i]==%s){MM[%d,%d]=C[2,i];}}' % (mon, row, col))
        lines.append('ring R=%d,(T,%s),dp;' % (char, ','.join(self.vars)))
        lines.append('ideal I=imap(R0,E); matrix MM=imap(R0,MM);')
        if chart is None:
            lines.append('I=I+ideal(1-T*n*(n-1));')     # n != 0, 1 (Rabinowitsch)
            lines.append('I=std(I);')
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){I=sat(I,minor(MM,3)); I=std(I);}')
        else:
            lines.append('ideal MI=minor(MM,3);')
            lines.append('I=I+ideal(1-T*n*(n-1)*MI[%d]);' % chart)
            lines.append('I=std(I);')
        lines.append('int dd=dim(I);')
        lines.append('if(size(I)==1 && deg(I[1])==0){print("RESULT unit");}')
        lines.append('else{print("RESULT dim="+string(dd));}')
        if extract:
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){print("VARS="+varstr(basering)); '
                         'print("GENS_BEGIN"); int ii; for(ii=1;ii<=size(I);ii++){print(string(I[ii]));} '
                         'print("GENS_END");}')
        lines.append('quit;')
        return '\n'.join(lines) + '\n'


def solve(A, types, char=0, timeout=60, extract=True, chart=None):
    S = EllipticSystem(A, types)
    status, out, secs = run_singular(S.singular_script(char=char, extract=extract, chart=chart),
                                     timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char}
    if status != 'ok':
        if status == 'error':
            res['error'] = out[-2000:]
        return res
    m = re.search(r'RESULT (\S+)', out)
    if not m:
        res['status'] = 'error'
        res['error'] = out[-2000:]
        return res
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


class EllipticPlaneSystem:
    """Same problem, plane-coefficient form (used for the census).

    Unknowns: n and the coordinates of m, S, D in the basis (x0^2, x0 x1, x1^2, y) of H^0(L).
    For sigma_c = l_c(m, S, D) = (al, be, ga, de) and its type tau_c:
        tau = 0:  de = 0                    and  be^2 - 4 al ga = 0
        tau = 1:  al - n ga = 0             and  de^2 - 4 (be + (1 + n) ga) ga = 0
        tau = 2:  be + al + n ga = 0        and  de^2 + 4 al ga = 0
        tau = 3:  al + n (be + ga) = 0      and  de^2 - 4 (be + ga) ga = 0
    (membership of sigma_c in V_tau = <g_tau, y, h_tau>, then sigma_c = A g + B y + C h with
    B^2 = 4 A C, i.e. sigma_c = (lam g^(1/2) + mu h^(1/2))^2).  Saturation: n (n - 1)
    (Rabinowitsch) and the 3 x 3 minors of the coefficient matrix of (m, S, D)."""

    def __init__(self, A, types):
        self.A = sorted(A)
        self.types = dict(zip(self.A, types))
        self.vars = ['n'] + ['%s%d' % (x, k) for x in 'mSD' for k in range(4)]

    def coords(self, c):
        i, j = c
        return ['(m%d+(%d)*S%d+(%d)*D%d)' % (k, i, k, j, k) for k in range(4)]

    @staticmethod
    def membership(tau, v):
        al, be, ga, de = v
        return {0: de, 1: '%s-n*%s' % (al, ga), 2: '%s+%s+n*%s' % (be, al, ga),
                3: '%s+n*(%s+%s)' % (al, be, ga)}[tau]

    def equations(self, c):
        al, be, ga, de = self.coords(c)
        tau = self.types[c]
        if tau == 0:
            return ['%s' % de, '%s^2-4*%s*%s' % (be, al, ga)]
        if tau == 1:
            return ['%s-n*%s' % (al, ga), '%s^2-4*(%s+(1+n)*%s)*%s' % (de, be, ga, ga)]
        if tau == 2:
            return ['%s+%s+n*%s' % (be, al, ga), '%s^2+4*%s*%s' % (de, al, ga)]
        return ['%s+n*(%s+%s)' % (al, be, ga), '%s^2-4*(%s+%s)*%s' % (de, be, ga, ga)]

    def singular_script(self, char=0, extract=False):
        eqs = [e for c in self.A for e in self.equations(c)]
        lines = ['option(redSB);', 'LIB "elim.lib";',
                 'ring R=%d,(T,%s),dp;' % (char, ','.join(self.vars)),
                 'ideal I=%s;' % ','.join(eqs),
                 'matrix MM[3][4]=%s;' % ','.join(self.vars[1:]),
                 'I=I+ideal(1-T*n*(n-1));',
                 'I=std(I);',
                 'if(!(size(I)==1 && deg(I[1])==0)){I=sat(I,minor(MM,3)); I=std(I);}']
        # W != V_tau for every tau (otherwise the map factors through the double cover of M_tau):
        # V_tau is the hyperplane given by the membership form of type tau applied to m, S and D
        for tau in range(4):
            gens = [self.membership(tau, ['%s%d' % (x, k) for k in range(4)]) for x in 'mSD']
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){I=sat(I,ideal(%s)); I=std(I);}' % ','.join(gens))
        lines += ['int dd=dim(I);',
                 'if(size(I)==1 && deg(I[1])==0){print("RESULT unit");}',
                 'else{print("RESULT dim="+string(dd));}']
        if extract:
            lines.append('if(!(size(I)==1 && deg(I[1])==0)){print("VARS="+varstr(basering)); '
                         'print("GENS_BEGIN"); int ii; for(ii=1;ii<=size(I);ii++){print(string(I[ii]));} '
                         'print("GENS_END");}')
        lines.append('quit;')
        return '\n'.join(lines) + '\n'


def solve_plane(A, types, char=0, timeout=60, extract=True):
    S = EllipticPlaneSystem(A, types)
    status, out, secs = run_singular(S.singular_script(char=char, extract=extract), timeout=timeout)
    res = {'status': status, 'seconds': round(secs, 2), 'char': char, 'formulation': 'plane'}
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
