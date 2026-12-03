"""Exact check: the six genus-one graph curves u2 = mu(u1) of 7f map into the quartics Q_A, Q_B, Q_C (hourglass track).

The six Moebius maps are the bijections {oo,1,w,w^2} -> {0,1,w,w^2} with no matching pair that are Moebius
(found by graphs.sage / graphs_fast.py).  Along u2 = mu(u1), Phi gives (m : S : D) with m = -2V, V^2 = R(u1);
Q_A, Q_B, Q_C involve m only through m^2 = 4 R(u1), so membership is a polynomial identity in u1 over Q(zeta6).
Run:  REPO/.venv/bin/python seven/hourglass/scripts/genus1_graphs_exact.py
"""
from itertools import permutations
from sympy import symbols, QQ, sqrt, Poly, cancel, together, fraction, expand, N
from sympy import I as Im

u = symbols('u')
K = QQ.algebraic_field(sqrt(-3))
w = (-1 + sqrt(-3)) / 2
z = (1 + sqrt(-3)) / 2          # zeta6, z^2 = w
INF = 'oo'
B1 = [INF, 1, w, w**2]
B2 = [0, 1, w, w**2]
match = {INF: 0, 1: 1}          # matching pairs (oo,0),(1,1),(w,w),(w^2,w^2)

def moebius(pairs):
    from sympy import Matrix
    rows = []
    for p, q in pairs:
        if p == INF: rows.append([1, 0, -q, 0])
        else: rows.append([p, 1, -q * p, -q])
    ns = Matrix(rows).nullspace()
    if len(ns) != 1: return None
    a, b, c, d = [expand(x) for x in ns[0]]
    return a, b, c, d

def eq(p, q):
    if p == INF or q == INF: return p == q
    return abs(complex(N(p - q, 30))) < 1e-20

def is_match(p, q):
    if p == INF: return eq(q, 0)
    return eq(p, q)

def app(M, p):
    a, b, c, d = M
    if p == INF:
        return INF if eq(c, 0) else expand(a / c)
    den = expand(c * p + d)
    return INF if eq(den, 0) else expand((a * p + b) / den)

maps = []
for perm in permutations(B2):
    if any(is_match(p, q) for p, q in zip(B1, perm)): continue
    M = moebius(list(zip(B1[:3], perm[:3])))
    if M is None: continue
    if not eq(app(M, B1[3]), perm[3]): continue
    maps.append((perm, M))
print("Moebius bijections onto B2 with no matching pair:", len(maps))

m2, S, D = symbols('m2 S D')
QA = 4*m2**2 - m2*(3*S**2 + 2*S*D + 3*D**2) + 4*S**2*D**2
QB = 4*m2**2 - m2*(4*S**2 + 4*S*D + 3*D**2) + 4*S**2*(S + D)**2
QC = 4*m2**2 - m2*(3*S**2 + 4*S*D + 4*D**2) + 4*D**2*(S + D)**2
for perm, (a, b, c, d) in maps:
    u1 = u; u2 = (a * u + b) / (c * u + d)
    t0 = u1**2 * u2 - 2 * u1 * u2**2 + 1
    t2 = -(u1**2 * u2**2 + u1 - 2 * u2)
    Vsq = (u1**3 - 1) * u2 * (u2**3 - 1)
    Sx = z**2 * t0 - z * t2; Dx = -z * t0 + z**2 * t2
    res = {}
    for name, Q in (("Q_A", QA), ("Q_B", QB), ("Q_C", QC)):
        val = Q.subs({m2: 4 * Vsq, S: Sx, D: Dx})
        num, den = fraction(together(val))
        res[name] = Poly(expand(num), u, domain=K).is_zero
    print("mu:", perm, " lies on:", [k for k, v in res.items() if v])
