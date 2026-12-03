# The unique non-degenerate family of lines with low-genus lifts on the semi-magic cube fourfold
# (general/CUBES.md section 3).  Exact checks:
#  1. the grid of the family, its rectangle identities, its zero magic sum;
#  2. the Kummer data: B = 3, W = (Z/3)^2, genus 1 (Riemann-Hurwitz), kappa-trivial locus = Fermat;
#  3. the root grid built from two points of the Fermat cubic, identically additive;
#  4. ranks of the Fermat cubic over Q, Q(zeta_3) and small quadratic fields, and one explicit
#     non-degenerate semi-magic square of nine distinct non-zero cubes over a quadratic field.
# Run:  sage general/scripts/latin_family.sage    (exact; under a minute)
R.<a,b,X,Y> = QQ[]
grid = matrix(R, [[a*X, -(a+b)*Y, -b*(X+Y)],
                  [b*Y, -a*(X+Y), -(a+b)*X],
                  [(a+b)*(X+Y), b*X, a*Y]])
# additive: M_rs + M_00 = M_r0 + M_0s
assert all(grid[r,s] + grid[0,0] - grid[r,0] - grid[0,s] == 0 for r in range(3) for s in range(3))
# semi-magic square from the additive grid (reindexing of the earlier attack): every row and column
# of it is a transversal of the grid; the transversal sums are
trans = [sum(grid[i, p[i]-1] for i in range(3)) for p in Permutations(3)]
print("transversal sums (all six):", trans)
# the three colour classes = the zeros of X, Y, X+Y on the line
groups = {X: [], Y: [], X+Y: []}
for r in range(3):
    for s in range(3):
        f = grid[r,s].factor()
        for L in groups:
            if R(L).divides(grid[r,s]):
                groups[L].append((r, s, grid[r,s] // R(L)))
for L, g in groups.items():
    print("cells vanishing at", L, "=0 :", g)
# distinctness / degeneracy locus of the family parameter (a:b)
vals = [grid[r,s] for r in range(3) for s in range(3)]
bad = set()
for i in range(9):
    for j in range(i+1, 9):
        d = (vals[i] - vals[j])
        # as a linear form in X, Y: identically zero iff both coefficients vanish
        c = [d.coefficient({X:1, Y:0}), d.coefficient({X:0, Y:1})]
        G = gcd(c[0], c[1])
        if G.degree() > 0:
            bad.add(G)
print("parameter values (a:b) with a repeated entry:", sorted(set(str(f) for g in bad for f, _ in g.factor())))

# Kummer analysis on the line, generic (a:b): orders of the nine forms at X=0, Y=0, X+Y=0 are 1.
# B = 3 with all inertia of order 3 -> |W| = 9, components 3^8/9 = 729, genus via Riemann-Hurwitz:
Wsize = 9; B = 3; e = 3
g = 1 + Wsize*(-2 + B*(1 - 1/e))/2
print("lift genus:", g, " components:", 3^8 // Wsize)
assert g == 1

# kappa trivial  <=>  within each group the coefficients are in one cube class:
#   a/b = alpha^3, -(a+b)/b = beta^3   <=>   alpha^3 + beta^3 + 1 = 0 (Fermat cubic).
# The root grid built from P1 = (alpha, beta, 1) and P2 = (x, y, z) on x^3 + y^3 + z^3 = 0:
S.<al,be,x,y,z> = QQ[]
F1 = al^3 + be^3 + 1
F2 = x^3 + y^3 + z^3
roots = matrix(S, [[al*x, be*y, z], [y, al*z, be*x], [be*z, x, al*y]])
cubes = roots.apply_map(lambda t: t^3)
I = S.ideal([F1, F2])
for r in range(3):
    for s in range(3):
        assert (cubes[r,s] + cubes[0,0] - cubes[r,0] - cubes[0,s]) in I
print("root grid from two Fermat points is additive modulo the two Fermat equations: OK")
# and it is the line family: a = alpha^3, b = 1, X = x^3, Y = y^3 (X + Y = -z^3)

# Mordell-Weil: x^3 + y^3 + z^3 = 0  ~  E: v^2 = u^3 - 432
E = EllipticCurve([0, 0, 0, 0, -432])
print("Fermat cubic over Q: rank", E.rank(), " torsion", E.torsion_order())
K3.<w> = CyclotomicField(3)
EK = E.change_ring(K3)
print("over Q(zeta_3): rank bound", EK.rank_bounds(), " torsion", EK.torsion_order())
# quadratic twists: rank over Q(sqrt D) = rank E(Q) + rank E^D(Q), E^D: v^2 = u^3 - 432 D^3
found = []
for D in [d for d in range(-30, 31) if d not in (0, 1) and ZZ(d).is_squarefree()]:
    ED = EllipticCurve([0, 0, 0, 0, -432*D^3])
    r = ED.rank()
    if r > 0:
        found.append((D, r))
print("squarefree D in [-30,30] with rank E^D(Q) > 0:", found)

def fermat_point_from_E(P, D):
    # E^D(Q) point (u, v) gives a point of v'^2 = u^3 - 432 over Q(sqrt D) with v' = v / sqrt(D)^3 * D^... ;
    # use the standard map from v^2 = u^3 - 432 to x^3 + y^3 = z^3: x = (36 + v)/(6u), y = (36 - v)/(6u).
    L.<t> = QuadraticField(D)
    u0, v0 = P[0], P[1]
    # (u0, v0) on v^2 = u^3 - 432 D^3  ->  (u0/D, v0/(D t)) on v^2 = u^3 - 432 over L
    U = L(u0) / D; V = L(v0) / (D * t)
    assert V^2 == U^3 - 432
    xx = (36 + V) / (6*U); yy = (36 - V) / (6*U)
    assert xx^3 + yy^3 == 1
    return L, (xx, yy, L(-1))   # x^3 + y^3 + (-1)^3 = 0

found.sort(key=lambda t: (abs(t[0]), t[0]))
example = None
for D, r in found:
    ED = EllipticCurve([0, 0, 0, 0, -432*D^3])
    G = ED.gens()[0]
    for m1, m2 in [(1, 1), (1, -1), (-1, 1), (1, 2), (2, 1)]:
        L, P1 = fermat_point_from_E(m1*G, D)
        _, P2 = fermat_point_from_E(m2*G, D)
        al0, be0 = P1[0]/P1[2], P1[1]/P1[2]
        xr, yr, zr = P2
        RG = matrix(L, [[al0*xr, be0*yr, zr], [yr, al0*zr, be0*xr], [be0*zr, xr, al0*yr]])
        CG = RG.apply_map(lambda t: t^3)
        entries = [CG[r,s] for r in range(3) for s in range(3)]
        if all(e != 0 for e in entries) and len(set(entries)) == 9:
            example = (D, m1, m2)
            break
    if example:
        break
D, m1, m2 = example
print("example from D = %d, points %d*G and %d*G" % example)
assert al0^3 + be0^3 + 1 == 0
assert xr^3 + yr^3 + zr^3 == 0
assert all(CG[r,s] + CG[0,0] - CG[r,0] - CG[0,s] == 0 for r in range(3) for s in range(3))
# convert to a semi-magic square by the reindexing of prior/cubes (row/column sums equal)
SM = matrix(L, 3, 3, lambda i, j: CG[(1 - i - j) % 3, (i - j + 2) % 3])
sums = [sum(SM.row(i)) for i in range(3)] + [sum(SM.column(j)) for j in range(3)]
assert len(set(sums)) == 1
print("explicit example over Q(sqrt(%d)): nine distinct non-zero cubes, semi-magic, common sum %s" % (D, sums[0]))
print("roots of the additive grid:")
print(RG)
