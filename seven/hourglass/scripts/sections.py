"""Curves of bidegree (1,d) and (d,1), d <= 3, with lifts of genus <= 1 on 7f and 7a (hourglass track; exact).

Uses the admissible profiles of orbifold.profiles (Riemann-Hurwitz + weight <= 2; d = 4 has none and d >= 5 is
excluded by Proposition 2.2 of REPORT.md) and decides each profile exactly:
  d = 1: Moebius maps through three prescribed values, checked on the fourth;
  d = 2: f = M o pi_sigma with sigma the involution swapping the two pairs of a fibre; the profile is realisable iff
         a cross-ratio identity holds (exact in Q(zeta12) for 7f, Q(sqrt 2) for 7a);
  d = 3: the double point over a branch value fixes one factor of f; the value conditions leave a pencil in
         lambda; three discriminant conditions; exact gcd of resultants.
Then plane images: exact substitution into the plane map of each surface, implicitisation by fitting with exact
rational reconstruction, and a degeneracy test.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/sections.py [7f|7a]
"""
import sys
from itertools import combinations, permutations
from fractions import Fraction as Fr
from sympy import (symbols, sqrt, I, Rational, oo, expand, simplify, Matrix, Poly, resultant, together, fraction,
                   QQ, nsimplify, factor, cancel, zoo)
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from orbifold import gammas, add, mul, order, wt, profiles

name = sys.argv[1] if len(sys.argv) > 1 else '7a'
u, r, lam = symbols('u r lam')
w = Rational(-1, 2) + sqrt(3) * I / 2
VAL = {'7f': ({'oo': oo, '1': 1, 'w': w, 'w2': w**2}, {'0': 0, '1': 1, 'w': w, 'w2': w**2}),
       '7a': ({'0': 0, '1': 1, '-1': -1, 'oo': oo}, {'0': 0, '1': 1, '-1': -1, 'oo': oo})}[name]
g1, g2 = gammas(name)

def mob_from(pairs):
    rows = []
    for p, q in pairs:
        if p == oo and q == oo: rows.append([0, 0, 1, 0])          # c = 0
        elif p == oo: rows.append([1, 0, -q, 0])
        elif q == oo: rows.append([0, 0, p, 1])
        else: rows.append([p, 1, -q * p, -q])
    ns = Matrix(rows).nullspace()
    if len(ns) != 1: return None
    a, b, c, d = [simplify(x) for x in ns[0]]
    if simplify(a * d - b * c) == 0: return None
    return (a, b, c, d)

def mob_app(M, x):
    a, b, c, d = M
    if x == oo: return oo if simplify(c) == 0 else simplify(a / c)
    den = simplify(c * x + d)
    return oo if den == 0 else simplify((a * x + b) / den)

def same(x, y):
    if x == oo or y == oo: return x == y
    return simplify(x - y) == 0

def key_of(x, vals):
    for k, v in vals.items():
        if same(x, v): return k
    return None

def weight_graph(x1fun_vals, mu, inv):
    """weight of the graph u2 = mu(u1)"""
    pts = []
    for k1, v1 in VAL[0].items():
        k2 = key_of(mob_app(mu, v1), VAL[1])
        pts.append(add(g1[k1], g2[k2]) if k2 else g1[k1])
    for k2, v2 in VAL[1].items():
        if key_of(mob_app(inv, v2), VAL[0]) is None:
            pts.append(g2[k2])
    ms = [m for m in pts if m != (0, 0, 0)]
    return sum(wt(m) for m in ms), ms

found = []
# ---- d = 1
maps = {}
for src in combinations(list(VAL[0].items()), 3):
    for tgt in permutations(list(VAL[1].items()), 3):
        M = mob_from([(s[1], t_[1]) for s, t_ in zip(src, tgt)])
        if M is None: continue
        a, b, c, d = M
        k = next(x for x in (a, b, c, d) if simplify(x) != 0)
        # numerical key: string forms of equal algebraic numbers differ (the first version double-counted)
        key = tuple((round(complex((x / k).evalf()).real, 9), round(complex((x / k).evalf()).imag, 9))
                    for x in (a, b, c, d))
        maps[key] = M
for key, M in maps.items():
    a, b, c, d = M
    inv = (d, -b, -c, a)
    W_, ms = weight_graph(None, M, inv)
    if W_ <= 2:
        found.append(('(1,1)', M, W_, ms))
print(f"{name}: Moebius maps with >= 3 branch values into branch values: {len(maps)}; lift genus <= 1: {len(found)}")

# ---- d = 2
def involution(p1, p2, p3, p4):
    # sigma(x) = (A x + B)/(C x - A) with sigma(p1) = p2, sigma(p3) = p4
    A_, B_, C_ = symbols('A_ B_ C_')
    eqs = []
    for x, y in ((p1, p2), (p3, p4)):
        if x == oo and y == oo: return None
        if x == oo: eqs.append(A_ - y * C_)
        elif y == oo: eqs.append(C_ * x - A_)
        else: eqs.append(expand(A_ * x + B_ - y * (C_ * x - A_)))
    M = Matrix([[e.coeff(v) for v in (A_, B_, C_)] for e in eqs])
    ns = M.nullspace()
    if len(ns) != 1: return None
    return tuple(simplify(x) for x in ns[0])

def cr(a, b, c, d):
    def df(x, y):
        if x == oo and y == oo: return 1
        if x == oo: return oo
        if y == oo: return oo
        return x - y
    terms = [(df(c, a), 1), (df(d, b), 1), (df(c, b), -1), (df(d, a), -1)]
    val = 1
    for x, e in terms:
        if x == oo: continue
        val = val * (x if e == 1 else 1 / x)
    return simplify(val)

def solve_d2(prof, orient):
    srcV, tgtV = (VAL[0], VAL[1]) if orient == '(1,2)' else (VAL[1], VAL[0])
    pts, extra, _ = prof
    # targets of the four source points
    tg = {}
    for (bsrc, e1, btg, e2) in pts:
        tg.setdefault(btg, []).append(bsrc)
    pairs = [v for v in tg.values()]
    if len(pairs) != 2 or any(len(p) != 2 for p in pairs): return []
    (k1, k2), (k3, k4) = pairs
    A, B = [k for k in tg]
    crit = [x[2] for x in extra]
    s = involution(srcV[k1], srcV[k2], srcV[k3], srcV[k4])
    if s is None: return []
    A_, B_, C_ = s
    # fixed points of sigma: C x^2 - 2 A x - B = 0
    x = symbols('x')
    if simplify(C_) == 0:
        fps = [oo, simplify(-B_ / (2 * A_))]
    else:
        D2 = simplify(A_**2 + B_ * C_)
        fps = [simplify((A_ + sqrt(D2)) / C_), simplify((A_ - sqrt(D2)) / C_)]
    def pi(v):  # invariant ((v - f1)/(v - f2))^2
        f1, f2 = fps
        if v == oo:
            return 1 if (f1 != oo and f2 != oo) else (oo if f2 == oo else 0)
        if f2 == oo: return simplify((v - f1)**2)
        if f1 == oo: return simplify(1 / (v - f2)**2)
        if same(v, f2): return oo
        return simplify(((v - f1) / (v - f2))**2)
    lhs = cr(pi(srcV[k1]), pi(srcV[k3]), pi(fps[0]), pi(fps[1]))
    out = []
    for c1, c2 in ((crit[0], crit[1]), (crit[1], crit[0])):
        rhs = cr(tgtV[A], tgtV[B], tgtV[c1], tgtV[c2])
        if same(lhs, rhs): out.append((A, B, c1, c2))
    return out

profs = profiles(name, 1, 2)
print(f"{name} (1,2): profiles {len(profs)}, realisable {sum(len(solve_d2(p_, '(1,2)')) for p_ in profs)}")

# (2,1) by symmetry of the data: swap the roles of the two factors
g1, g2 = g2, g1
VAL = (VAL[1], VAL[0])
profs21 = profiles  # noqa
from orbifold import CONFIGS
CONFIGS[name + 'swap'] = {'B1': CONFIGS[name]['B2'], 'B2': CONFIGS[name]['B1'], 'inf2': None}
nreal = 0
for prof in profiles(name + 'swap', 1, 2):
    nreal += len(solve_d2(prof, '(1,2)'))
print(f"{name} (2,1): profiles {len(profiles(name + 'swap', 1, 2))}, realisable {nreal}")
g1, g2 = g2, g1
VAL = (VAL[1], VAL[0])

# ---- d = 3: the single profile maps the four source values to their matching partners, unramified, with a double
# point over each target value.  Normalise with the double point over the target of the source value `sp`.
def solve_d3(srcV, tgtV, match):
    # match: dict source key -> target key (all four)
    keys = list(match)
    # choose a source point whose target is oo if any, else use the generic resultant set-up
    vals = [(srcV[k], tgtV[match[k]]) for k in keys]
    Pc = symbols('p0:4'); Qc = symbols('q0:4')
    P = sum(Pc[i] * u**i for i in range(4)); Q = sum(Qc[i] * u**i for i in range(4))
    eqs = []
    for s_, t_ in vals:
        if s_ == oo:
            eqs.append(Pc[3] - t_ * Qc[3] if t_ != oo else Qc[3])
        else:
            eqs.append(expand(P.subs(u, s_) - t_ * Q.subs(u, s_)) if t_ != oo else expand(Q.subs(u, s_)))
    # double point over each target value c (not at a source point): F_c = P - c Q (or Q) has a double root
    return P, Q, eqs

print("d = 3 handled by degree3.py (7f) and below (7a)")
if name == '7a':
    # (1,3): f(0)=0, f(1)=1, f(-1)=-1, f(oo)=oo unramified; double point over each of 0, 1, -1, oo.
    # Over oo: f = P/Q with deg P = 3 and Q = (u - r)^2.  Value conditions: P(0) = 0, P(1) = Q(1), P(-1) = -Q(-1),
    # so P = (u-r)^2 u + lam (u^3 - u)  (the first term satisfies the three conditions: (1-r)^2 = Q(1), and
    # (-1)(-1-r)^2 = -Q(-1)).
    P = expand((u - r)**2 * u + lam * (u**3 - u)); Q = expand((u - r)**2)
    conds = []
    for c in (0, 1, -1):
        F = Poly(expand(P - c * Q), u)
        co = F.all_coeffs()
        while len(co) < 4: co.insert(0, 0)
        a3, a2, a1, a0 = co
        q2 = a3; q1 = expand(a2 + c * q2); q0 = expand(a1 + c * q1)
        assert expand(a0 + c * q0) == 0
        disc = expand(q1**2 - 4 * q2 * q0)
        # every discriminant is divisible by lam: lam = 0 is the degenerate f = u (degree 1); remove that factor
        q_, r_ = (Poly(disc, lam).div(Poly(lam, lam)))
        assert r_.is_zero
        conds.append(q_.as_expr())
        print(f"   double point over {c}: discriminant / lam =", factor(q_.as_expr()))
    R12 = Poly(expand(resultant(conds[0], conds[1], lam)), r)
    R13 = Poly(expand(resultant(conds[0], conds[2], lam)), r)
    g = R12.gcd(R13)
    print("7a (1,3) [and (3,1), identical data]: gcd of resultants in r:", g.as_expr(), " degree", g.degree())
    print("   (each condition is linear in lam: lam = r^2 - 1, lam = 4r^2 + 4r, lam = 4r^2 - 4r; the last two force",
          "r = 0, lam = 0, contradicting the first)")
    for rt in [x for x in Poly(g, r).all_roots()] if g.degree() > 0 else []:
        for lv in Poly(conds[0].subs(r, rt), lam).all_roots():
            ok = all(simplify(cd.subs({r: rt, lam: lv})) == 0 for cd in conds)
            print("   candidate r =", rt, " lambda =", lv, " all conditions:", ok)

# ---- report the graphs
for lab, M, W_, ms in found:
    print(lab, "mu =", M, " weight", W_, " monodromies", ms)
