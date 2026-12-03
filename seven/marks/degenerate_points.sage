# PART4, section 1: which degenerate points of a family's line lift to rational points of the (twisted)
# cover? Degenerate locus Delta = the nine cell lines (an entry vanishes) and the eight coincidence lines
# aS + bD = 0, (a,b) in {(1,0),(0,1),(1,1),(1,-1),(1,2),(1,-2),(2,1),(2,-1)} (two entries coincide).
# A line family is P(t) = P1 + t*P2 (t = oo is P2). On the cover y_c^2 = d_c l_c(P) (c in A, up to a common
# factor) the fibre over t0 has a rational point iff the leading coefficients d_c u_c of the cells
# (l_c = (t - t0)^{e_c} u_c + ..., e_c in {0,1}) fall into one square class within each parity e_c.
# Run: PRIV/run6 timeout 600 sage degenerate_points.sage
R.<t> = QQ[]
COINC = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1)]
ALL = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
def val(c, P): return P[0] + c[0]*P[1] + c[1]*P[2]
def sqcls(x):
    x = QQ(x); return x.sign() * ZZ(x.numerator()*x.denominator()).squarefree_part().abs()
def fibre_rational(A, d, P1, P2):
    """P1 = point (t = 0 chart), P2 = direction; analyse t = 0."""
    lead = {}
    for c, dc in zip(A, d):
        l0, l1 = val(c, P1), val(c, P2)
        lead[c] = (0, dc*l0) if l0 != 0 else (1, dc*l1)
    out = []
    for e in (0, 1):
        cl = {sqcls(v) for (ee, v) in lead.values() if ee == e and v != 0}
        if len(cl) > 1:
            return False
    return True
def degenerate_points(P1, P2):
    """rational t in P^1 (None = oo) where the line meets Delta, with the reasons"""
    pts = {}
    forms = [(f"cell{c}", lambda P, c=c: val(c, P)) for c in ALL] + \
            [(f"{a}S{b:+d}D", lambda P, a=a, b=b: a*P[1] + b*P[2]) for a, b in COINC]
    for name, f in forms:
        g = f(P1) + t*f(P2)
        if g == 0:
            pts.setdefault("whole line", []).append(name); continue
        if g.degree() == 0:
            pts.setdefault(None, []).append(name); continue
        pts.setdefault(g.roots()[0][0], []).append(name)
    return pts
def report(label, A, d, P1, P2, note=""):
    P1, P2 = vector(QQ, P1), vector(QQ, P2)
    print(f"== {label} {note}")
    pts = degenerate_points(P1, P2)
    if "whole line" in pts:
        print("   line inside Delta:", pts.pop("whole line"))
    rat = []
    for t0, why in sorted(pts.items(), key=lambda kv: (kv[0] is None, kv[0] if kv[0] is not None else 0)):
        Q0, dirn = (P2, P1) if t0 is None else (P1 + t0*P2, P2)
        ok = fibre_rational(A, d, Q0, dirn)
        g = gcd(list(Q0)); Qn = tuple(ZZ(x) for x in (Q0/g*lcm([QQ(x).denominator() for x in Q0/g])))
        print(f"   {'t=oo' if t0 is None else 't='+str(t0):>14} (m:S:D) = {Qn}: {', '.join(why):<40} rational lift: {ok}")
        if ok: rat.append(Qn)
    print(f"   -> degenerate rational points on the lift: {rat if rat else 'NONE'}"
          f"{'  (P0 among them)' if (1,0,0) in rat else ''}", flush=True)

# the five infinite families on non-trivial twists (seven/campedelli, section 5; canonical coordinates)
A7c = [(-1,-1),(-1,1),(0,0),(0,1),(1,-1),(1,0),(1,1)]
A7d = [(-1,0),(0,-1),(0,0),(0,1),(1,-1),(1,0),(1,1)]
A7h = [(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0),(1,1)]
report("7c twist (1,1,1,-2,1,-2,-2), line 3m+S+D=0 (genus 0)", A7c, [1,1,1,-2,1,-2,-2], (50,-99,-51), (0,1,-1))
report("7d twist (1,-3,3,1,-1,-3,3), line 2m+S=0 (genus 0)", A7d, [1,-3,3,1,-1,-3,3], (1,-2,26), (0,0,1))
report("7d twist (1,1,3,-3,3,-3,-1), line 2m+S=0 (genus 0)", A7d, [1,1,3,-3,3,-3,-1], (1,-2,-26), (0,0,1))
report("7h twist (1,3,2,6,3,6,1), line m-2S+D=0 (genus 1, rank 1)", A7h, [1,3,2,6,3,6,1], (73,25,-23), (1,0,-1))
report("7h twist (1,6,2,3,6,3,2), line m+S-2D=0 (genus 1, rank 1; mirror)", A7h, [1,6,2,3,6,3,2], (73,-23,25), (1,-1,0))

# the sixteen six-square lines through the Bremner-Sallows board (six_square_lines.sage), trivial twist
m0, S0, D0 = 180625, -41496, 138600
SEVEN = [c for c in ALL if c not in [(-1, 0), (-1, 1)]]
Q = {"row-1": (1,1,0), "row0": (0,1,0), "row1": (-1,1,0), "col-1": (1,0,1), "col0": (0,0,1), "col1": (-1,0,1),
     "diag+": (0,1,-1), "diag-": (0,1,1)}
CS = {"row-1": [(-1,j) for j in (-1,0,1)], "row0": [(0,j) for j in (-1,0,1)], "row1": [(1,j) for j in (-1,0,1)],
      "col-1": [(i,-1) for i in (-1,0,1)], "col0": [(i,0) for i in (-1,0,1)], "col1": [(i,1) for i in (-1,0,1)],
      "diag+": [(k,k) for k in (-1,0,1)], "diag-": [(k,-k) for k in (-1,0,1)]}
for drop in SEVEN:
    A6 = [c for c in SEVEN if c != drop]
    for name in Q:
        if all(c in A6 for c in CS[name]):
            report(f"six-square A = seven minus {drop}, line P_B + t q_{name}", A6, [1]*6, (m0, S0, D0), Q[name])
