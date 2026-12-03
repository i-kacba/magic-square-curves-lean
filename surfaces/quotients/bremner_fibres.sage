# Bremner's square on the elliptic fibrations of its six-square K3 surfaces.
#
# A_Br = all cells except m-S and m-S+D (configuration A1).  The collinear
# triples inside A_Br give four triple points Q.  For each Q and each six-subset
# B of A_Br containing the three lines through Q:
#  (i)  the pencil of lines through Q is an elliptic fibration of X_B (fibres:
#       genus-1 components over the lines); the fibre through Bremner's point P
#       is the curve {a_c + b_c s = square, c in B not through Q} on the line
#       P + sQ, with Jacobian E_P : Y^2 = prod_c (a_c + b_c s) and the point
#       R = (0, prod sqrt(a_c)) coming from Bremner's square.  We print the rank
#       of E_P(Q) (PARI ellrank bounds), the torsion subgroup and whether R is
#       torsion.
#  (ii) the same pencil on the double sextic Y_B : y^2 = prod_B l_c is an
#       elliptic fibration over P^1_t with Weierstrass model
#       W^2 = kappa(t) prod_c (z - e_c(t)); we print its singular fibres (Kodaira
#       types from the valuations of c4, c6 and the discriminant) and the
#       geometric Mordell-Weil rank rho - 2 - sum(m_v - 1) with rho = rho(X_B)
#       from Auel-Singer, Table 2 (isogenous K3 surfaces share rho).
#
# Run:  sage bremner_fibres.sage
import itertools

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
def form(c): return vector(QQ, [1, c[0], c[1]])
def name(c):
    s = 'm'
    if c[0]: s += '+S' if c[0] > 0 else '-S'
    if c[1]: s += '+D' if c[1] > 0 else '-D'
    return s

PBr = vector(QQ, [180625, -41496, 138600])
ABr = [c for c in CELLS if c not in [(-1, 0), (-1, 1)]]
assert all(form(c) * PBr == QQ(form(c) * PBr).sqrt()^2 for c in ABr)

LINES = [[(a, j) for j in (-1, 0, 1)] for a in (-1, 0, 1)] + [[(i, b) for i in (-1, 0, 1)] for b in (-1, 0, 1)] \
      + [[(-1, -1), (0, 0), (1, 1)], [(-1, 1), (0, 0), (1, -1)]]
triples = [t for t in LINES if all(c in ABr for c in t)]

# Bremner's labels for the six-subsets (from sixsets.txt, own coordinates)
LABEL = {(-1, -1): 'XIII', (0, -1): 'X', (0, 0): 'XV', (0, 1): 'IV', (1, -1): 'VII', (1, 0): 'XI', (1, 1): 'VIII'}
RHO = {'XIII': 20, 'X': 19, 'XV': 18, 'IV': 20, 'VII': 19, 'XI': 19, 'VIII': 18}

R.<t> = QQ[]
Ft = R.fraction_field()

def kodaira(vc4, vc6, vD):
    """Kodaira type and (number of components - 1) from minimal valuations (char 0)."""
    if vD == 0: return ('I0', 0)
    if vc4 == 0: return ('I%d' % vD, vD - 1)
    if vD == 2: return ('II', 0)
    if vD == 3: return ('III', 1)
    if vD == 4: return ('IV', 2)
    if vD == 6: return ('I0*', 4)
    if vD > 6 and vc4 == 2: return ('I%d*' % (vD - 6), vD - 6 + 4)
    if vD == 8: return ('IV*', 6)
    if vD == 9: return ('III*', 7)
    if vD == 10: return ('II*', 8)
    return ('?', 0)

for tri in triples:
    # triple point Q: common zero of the three forms
    Q = matrix(QQ, [form(c) for c in tri[:2]]).right_kernel().basis()[0]
    assert all(form(c) * Q == 0 for c in tri)
    print('=' * 78)
    print('triple point Q =', Q, ' lines', [name(c) for c in tri])
    for drop in ABr:
        if drop in tri:
            continue
        B = [c for c in ABr if c != drop]
        lab = LABEL[drop]
        others = [c for c in B if c not in tri]
        # (i) fibre through Bremner on X_B
        a = [form(c) * PBr for c in others]
        b = [form(c) * Q for c in others]
        assert all(x.is_square() for x in a)
        # Y^2 = prod (a_c + b_c s); move to Weierstrass form x = prod(b) * s ...
        Rs.<s> = QQ[]
        cub = prod(a[k] + b[k] * s for k in range(3))
        lc = cub.leading_coefficient()
        # Y^2 = lc*(s - r1)(s - r2)(s - r3): put X = lc*s, Y' = lc*Y
        E = EllipticCurve([0, (cub(s=s / lc) * lc^2).list()[2], 0, (cub(s=s / lc) * lc^2).list()[1],
                           (cub(s=s / lc) * lc^2).list()[0]])
        Rpt = E(0, lc * prod(x.sqrt() for x in a))
        Em = E.minimal_model()
        rk = pari(Em).ellrank()
        tors = E.torsion_order()
        isT = Rpt.has_finite_order()
        print(f"  B = A minus {name(drop)} ({lab}, rho = {RHO[lab]}):  fibre through Bremner: "
              f"conductor {Em.conductor().factor()}, rank bounds {rk[0]}..{rk[1]}, torsion {tors}, "
              f"Bremner's point {'TORSION' if isT else 'of infinite order'}")
        # (ii) pencil on the double sextic Y_B: line through Q and V(t) = (1, t, 0) or similar
        V0 = vector(QQ, [1, 0, 0]); V1 = vector(QQ, [0, 1, 0]); V2 = vector(QQ, [0, 0, 1])
        # choose a base line not through Q
        for (P0, P1) in [(V0, V1), (V0, V2), (V1, V2)]:
            if matrix([Q, P0, P1]).det() != 0:
                break
        Vt = [P0[k] + t * P1[k] for k in range(3)]
        k_thru = [sum(form(c)[k] * Vt[k] for k in range(3)) for c in tri]        # l_c(V(t)), c through Q
        q = [form(c) * Q for c in others]
        ell = [sum(form(c)[k] * Vt[k] for k in range(3)) for c in others]
        # point Q + s V(t): l_c = s * k_c (c through Q), q_c + s * ell_c otherwise;
        # y^2 = s^3 prod k_c prod (q_c + s ell_c); z = 1/s: W^2 = prod k_c * prod (q_c z + ell_c)
        kappa = prod(k_thru) * prod(q)
        e = [-ell[k] / q[k] for k in range(3)]
        # W^2 = kappa prod (z - e_c): twist to W'^2 = prod (z' - kappa e_c), z' = kappa z
        roots = [kappa * x for x in e]
        a2 = -sum(roots); a4 = roots[0] * roots[1] + roots[0] * roots[2] + roots[1] * roots[2]; a6 = -prod(roots)
        EE = EllipticCurve(Ft, [0, a2, 0, a4, a6])
        c4, c6, Dl = EE.c4(), EE.c6(), EE.discriminant()
        places = set()
        for f in (c4, c6, Dl):
            if f == 0:
                continue
            for g in (Ft(f).numerator(), Ft(f).denominator()):
                for p, _ in g.factor():
                    places.add(p)
        fibres = []
        total_e = 0
        corr = 0
        corrX = 0          # Shioda-Tate correction on X_B (base change to C, ramified over the roots of kappa)
        totX = 0
        kroots = [p for p, _ in R(prod(k_thru)).factor()] if R(prod(k_thru)).degree() > 0 else []
        kdeg = R(prod(k_thru)).degree()
        def val(f, p):
            f = Ft(f)
            if f == 0:
                return 99
            return f.numerator().valuation(p) - f.denominator().valuation(p) if p != 'inf' else \
                (f.denominator().degree() - f.numerator().degree())
        # minimal model locally: reduce (vc4, vc6, vD) by (4, 6, 12) as needed
        for p in list(places) + ['inf']:
            vc4, vc6, vD = val(c4, p), val(c6, p), val(Dl, p)
            # the model is defined with weights (4, 6, 12) for a K3 at infinity: shift
            if p == 'inf':
                vc4, vc6, vD = vc4 + 8, vc6 + 12, vD + 24
            while vc4 >= 4 and vc6 >= 6 and vD >= 12:
                vc4, vc6, vD = vc4 - 4, vc6 - 6, vD - 12
            while vD < 0 or vc4 < 0 or vc6 < 0:
                vc4, vc6, vD = vc4 + 4, vc6 + 6, vD + 12
            typ, contrib = kodaira(min(vc4, 99), min(vc6, 99), vD)
            deg = 1 if p == 'inf' else p.degree()
            ram = (p in kroots) if p != 'inf' else (kdeg < 3)
            if typ != 'I0':
                fibres.append((typ, deg, 'ram' if ram else 'unram'))
                total_e += deg * vD
                corr += deg * contrib
            # pull back to C: ramified (index 2) points: I_n -> I_2n, I_n* -> I_2n; unramified: 4 copies
            if ram:
                if typ.startswith('I') and typ.endswith('*'):
                    n = int(typ[1:-1]); newn = 2 * n
                elif typ.startswith('I'):
                    n = int(typ[1:]); newn = 2 * n
                else:
                    newn = None
                if newn is None:
                    totX = None
                elif totX is not None:
                    totX += 2 * deg * newn
                    corrX += 2 * deg * max(newn - 1, 0)
            elif totX is not None:
                totX += 4 * deg * vD
                corrX += 4 * deg * contrib
        print(f"      Y_B pencil: singular fibres {sorted(fibres)}; Euler number {total_e} "
              f"(24 expected); geometric MW rank = {RHO[lab]} - 2 - {corr} = {RHO[lab] - 2 - corr}")
        if totX is not None:
            print(f"      X_B fibration (base change to C): Euler number {totX} (24 expected); "
                  f"geometric MW rank = {RHO[lab]} - 2 - {corrX} = {RHO[lab] - 2 - corrX}")
