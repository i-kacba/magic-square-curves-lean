# PART4, section 1: genus-1 six-square families on lines through the Bremner-Sallows board P_B,
# as a test of "infinite family => passes through P0 = (1:0:0)".
#
# For a six-cell subset A6 of Bremner's seven square cells and a complete grid line L of A6, the plane
# line through P_B and the common zero q_L of the three cells of L is P_B + t q_L. On it the cells of L
# are CONSTANT (equal to their squares at P_B), and the other three cells are affine in t. The lift
# component is therefore C_L : y_k^2 = c_k(t) (k = 1,2,3), a (Z/2)^2-cover of P^1 branched at the three
# zeros and t = oo: genus 1, with the rational point above t = 0 (P_B). Since c_k have rational roots,
# C_L -> E_L : Y^2 = c1 c2 c3 is multiplication by 2 up to isomorphism, so C_L(Q) is infinite iff
# rank E_L(Q) > 0. We print: complete rows/columns of A6 (hypothesis of Theorem L), whether the line
# meets P0, the order of the image of P_B on E_L, rank bounds, and which DEGENERATE points of the line
# (t = oo, i.e. q_L where L's cells vanish; t = t_k where c_k vanishes) lift to rational points.
# Run: PRIV/run6 timeout 600 sage six_square_lines.sage
m0, S0, D0 = 180625, -41496, 138600            # Bremner orientation: non-squares at (-1,0), (-1,1)
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
SEVEN = [c for c in CELLS if c not in [(-1, 0), (-1, 1)]]
def val(c, P): return P[0] + c[0]*P[1] + c[1]*P[2]
for c in SEVEN:
    assert ZZ(val(c, (m0, S0, D0))).is_square()
LINES = {**{f"row{i}": ([(i, j) for j in (-1, 0, 1)], (-i, 1, 0)) for i in (-1, 0, 1)},
         **{f"col{j}": ([(i, j) for i in (-1, 0, 1)], (-j, 0, 1)) for j in (-1, 0, 1)},
         "diag+": ([(k, k) for k in (-1, 0, 1)], (0, 1, -1)), "diag-": ([(k, -k) for k in (-1, 0, 1)], (0, 1, 1))}
R.<t> = QQ[]
PB = vector(QQ, [m0, S0, D0])
def issq(x): return x != 0 and QQ(x).is_square()
for drop in SEVEN:
    A6 = [c for c in SEVEN if c != drop]
    rows = [i for i in (-1, 0, 1) if all((i, j) in A6 for j in (-1, 0, 1))]
    cols = [j for j in (-1, 0, 1) if all((i, j) in A6 for i in (-1, 0, 1))]
    for name, (cs, q) in LINES.items():
        if not all(c in A6 for c in cs):
            continue
        q = vector(QQ, q)
        others = [c for c in A6 if c not in cs]
        cf = [val(c, PB) + t*val(c, q) for c in others]
        assert all(val(c, q) == 0 for c in cs)
        if any(f.degree() < 1 for f in cf) or len({f.roots()[0][0] for f in cf}) < 3:
            print(f"drop {drop} {name}: degenerate line (cells coincide or are constant)"); continue
        cub = prod(cf)
        a3, a2, a1, a0 = [cub[k] for k in (3, 2, 1, 0)]
        E = EllipticCurve([0, a2, 0, a1*a3, a0*a3^2])   # X = a3 t, Y = a3 y
        P = E(0, a3*sqrt(a0))
        n = P.order()
        lo, hi = pari(E).ellrank()[:2]
        through_P0 = matrix(QQ, [list(PB), list(q), [1, 0, 0]]).det() == 0
        lead = [f[1] for f in cf]
        oo_rational = all(issq(lead[0]*b) for b in lead[1:])
        tk = [f.roots()[0][0] for f in cf]
        zero_rational = [k for k in range(3) if all(issq(cf[l](tk[k])) for l in range(3) if l != k)]
        print(f"drop {drop}: rows {rows} cols {cols} | {name}: P0 on line {through_P0}; "
              f"ord(P_B) {n}; rank in [{lo},{hi}]; N = {E.conductor().factor()}; "
              f"q_L lifts rationally {oo_rational}; cells vanishing at rational lifts {[others[k] for k in zero_rational]}",
              flush=True)
