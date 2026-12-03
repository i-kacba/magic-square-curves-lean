# Test of Theorem F'' (PART2.md, section 1.4) on the nine-square surface V, against Auel-Singer.
#
# Auel-Singer (arXiv:2609.09351v1, section 4) project V to the quartic del Pezzo surface
#   S1: A^2 + B^2 + C^2 = 3M^2,  A^2 + D^2 - C^2 = M^2   in P^4 = [A:B:C:D:M]
# (their orbit 1; the other cells are E^2 = 2M^2 - D^2, F^2 = 2M^2 - C^2, G^2 = 2M^2 - B^2,
# H^2 = 2M^2 - A^2) and pull back its 16 lines. They describe the resulting new divisor classes as
# "defined over Q(i, sqrt 2, sqrt 3, sqrt 5)" with components of genus 5 (degree 8) or 17 (degree 16).
# V has good reduction at 5, so a component of negative self-intersection cannot need sqrt 5.
#
# This script finds the 16 lines over Qbar and, for each, the field of definition of the components of
# its preimage in V: the field of the line together with sqrt(kappa) for the relation constants of the
# four quadrics on the line (Proposition C2 of search/low-degree, over the field of the line). It
# reports genus, degree, the self-intersection of a smooth component (K_V = O(3)), and the primes
# ramified in the field.
#
# Run from the repository root: sage exotic/second/scripts/as_lines_test.sage
# Output: exotic/second/data/as_lines_test.json
import itertools, json, os

R.<u1, u2, u3, v1, v2, v3> = QQ[]
# line through p = (1, 0, u1, u2, u3) and q = (0, 1, v1, v2, v3) in coordinates (A, B, C, D, M)
Q1 = lambda x: x[0]^2 + x[1]^2 + x[2]^2 - 3*x[4]^2
Q2 = lambda x: x[0]^2 + x[3]^2 - x[2]^2 - x[4]^2
S.<s, t> = R[]
X = [s, t, u1*s + v1*t, u2*s + v2*t, u3*s + v3*t]
eqs = []
for Q in (Q1, Q2):
    f = Q(X)
    eqs += [f.coefficient({s: 2, t: 0}), f.coefficient({s: 1, t: 1}), f.coefficient({s: 0, t: 2})]
I = R.ideal(eqs)
assert I.dimension() == 0
sols = I.variety(QQbar)
print('lines found:', len(sols))
out = []
fields = set()
for sol in sols:
    vals = [sol[u1], sol[u2], sol[u3], sol[v1], sol[v2], sol[v3]]
    K, elems, _ = number_field_elements_from_algebraics(vals, minimal=True)
    K = K.absolute_field('a') if hasattr(K, 'absolute_field') and K.degree() > 1 else K
    if K.degree() > 1:
        K, elems, _ = number_field_elements_from_algebraics(vals, minimal=True)
    U1, U2, U3, W1, W2, W3 = elems
    P.<x, y> = K[]
    L = [x, y, U1*x + W1*y, U2*x + W2*y, U3*x + W3*y]
    A_, B_, C_, D_, M_ = L
    quads = [2*M_^2 - D_^2, 2*M_^2 - C_^2, 2*M_^2 - B_^2, 2*M_^2 - A_^2]
    data = []
    facs = []
    for q in quads:
        fa = q.factor()
        c = fa.unit()
        od = []
        for g, e in fa:
            lc = g.lc()
            c *= lc ^ e
            gm = g / lc
            if e % 2:
                od.append(gm)
                if gm not in facs:
                    facs.append(gm)
        data.append((c, od))
    vecs = [vector(GF(2), [1 if g in od else 0 for g in facs]) for c, od in data]
    rels = []
    for bits in itertools.product([0, 1], repeat=4):
        if sum(bits) == 0:
            continue
        v = sum((vecs[k] for k in range(4) if bits[k]), vector(GF(2), len(facs)))
        if v == 0:
            rels.append(prod(data[k][0] for k in range(4) if bits[k]))
    r = matrix(GF(2), vecs).rank() if facs else 0
    B = sum(g.degree() for g in facs)
    genus = 1 + 2^(r - 2) * (B - 4) if r >= 1 else 0
    deg_component = 2^r                     # degree in P^8 of a component (the line has degree 1)
    # field of the components: K(sqrt kappa)
    Kc = K
    for kap in rels:
        z = polygen(Kc)
        f = z^2 - Kc(kap)
        if f.is_irreducible():
            Kc = Kc.extension(f, 'b%d' % Kc.degree()).absolute_field('c%d' % (2 * Kc.degree()))
    Kabs = Kc.absolute_field('w') if Kc.degree() > 1 and not Kc.is_absolute() else Kc
    ram = sorted(ZZ(Kabs.discriminant()).prime_factors()) if Kabs.degree() > 1 else []
    self_int = (2 * genus - 2 - 3 * deg_component) if genus is not None else None
    out.append({'line_field_degree': int(K.degree()), 'r': int(r), 'B': int(B), 'genus': int(genus),
                'component_degree': int(deg_component), 'Y2_if_smooth': int(self_int),
                'component_field_degree': int(Kabs.degree()), 'ramified_primes': [int(p) for p in ram]})
    fields.add(tuple(ram))
    print('line over degree', K.degree(), '| r =', r, 'B =', B, 'genus', genus, 'degree', deg_component,
          '| Y^2 if smooth', self_int, '| component field degree', Kabs.degree(), 'ramified at', ram)
print('primes ramified in some component field:', sorted(set(p for f in fields for p in f)))
json.dump(out, open(os.path.join(os.getcwd(), 'exotic', 'second', 'data', 'as_lines_test.json'), 'w'), indent=1)
