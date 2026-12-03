# Smoke test for Sage: elliptic curves, plane-curve genus, Riemann-Roch,
# point counts of a complete intersection over F_p, lattice reduction.
# Run: sage tools/checks/sage_check.sage
from itertools import product

# 1. Elliptic curve: congruent-number curve for n = 7, y^2 = x^3 - 49x.
E = EllipticCurve([-49, 0])
print("E:", E, " conductor", E.conductor())
print("rank (mwrank) =", E.rank(), " analytic rank =", E.analytic_rank())
print("generators =", E.gens(), " torsion order =", E.torsion_order())
P = E.gens()[0]
print("canonical height of first generator =", P.height())

# 2. Geometric genus of singular projective plane curves (Singular backend).
R.<x, y, z> = QQ[]
for name, F in [("nodal cubic", y^2*z - x^3 - x^2*z),
                ("Fermat quartic", x^4 + y^4 - z^4),
                ("quartic irreducible over Q only", (x^2 - z^2)^2 + (y^2 - z^2)^2 - z^4)]:
    C = Curve(F)
    print(f"{name}: arithmetic genus {C.arithmetic_genus()}, geometric genus {C.genus()}, "
          f"smooth {C.is_smooth()}, rational singular points {C.singular_points()}")
# Pitfall: genus() assumes geometric irreducibility. The last quartic is irreducible over Q
# but splits into two conics over Q(sqrt 2), so genus() returns 0 + 0 - (2 - 1) = -1.
print("over Q(sqrt 2):", F.change_ring(QuadraticField(2)).factor())

# 3. Function field and Riemann-Roch space on y^2 = x^3 - 49x.
K.<t> = FunctionField(QQ)
S.<w> = K[]
L.<v> = K.extension(w^2 - (t^3 - 49*t))
print("function field genus =", L.genus())
inf = L.places_infinite()[0]
V, from_V, to_V = (3*inf).function_space()
print("dim L(3*infinity) =", V.dimension(), " basis:", [from_V(b) for b in V.basis()])

# 4. Point count over F_p of a complete intersection from the magic-square covers:
#    cells m, m+S, m-S, m+D, m-D squared: X^2 = 2*Z^2 - Y^2 style relations
#    x1^2 + x2^2 = 2 x0^2, x3^2 + x4^2 = 2 x0^2 in P^4 (two quadrics, a quartic del Pezzo surface).
for p in [5, 7, 11, 13]:
    A.<x0, x1, x2, x3, x4> = ProjectiveSpace(GF(p), 4)
    X = A.subscheme([x1^2 + x2^2 - 2*x0^2, x3^2 + x4^2 - 2*x0^2])
    n_sage = X.count_points(1)[0]
    # Independent brute force over affine cones: (#nonzero solutions)/(p-1).
    F = GF(p)
    sq = {}
    for a, b in product(F, repeat=2):
        sq[a^2 + b^2] = sq.get(a^2 + b^2, 0) + 1
    cone = sum(sq.get(2*c^2, 0)^2 for c in F) - 1
    print(f"p={p}: #X(F_p) Sage = {n_sage}, brute force = {cone // (p - 1)}, dim X = {X.dimension()}")
    assert n_sage == cone // (p - 1)

# 5. Lattice reduction.
M = matrix(ZZ, [[1, 0, 0, 12345], [0, 1, 0, 23456], [0, 0, 1, 34567]])
print("LLL reduced rows:", M.LLL().rows())

# 6. GAP through libgap: symmetry group of the 3x3 grid (dihedral, order 8).
G = libgap.eval("Group((1,3,9,7)(2,6,8,4), (1,3)(4,6)(7,9))")
print("GAP group order =", G.Order(), " structure =", G.StructureDescription())
