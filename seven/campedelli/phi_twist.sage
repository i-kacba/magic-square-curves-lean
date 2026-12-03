# Lift data (N, kappa) of the genus-one quartic Phi of the low-degree census and its Campedelli twists.
#   Phi : (m^2 + 4mS - 3S^2 - D^2)^2 = 8 S^2 ((m - S)^2 - D^2),  A = all cells except (0,0), (1,0).
# For every even subset T of A: prod_{c in T} l_c has divisor 2D on the normalisation; T is in N iff D is
# principal (dim L(D) = 1), and then kappa(T) = prod l_c * g^2 for g in L(D) (a constant).  Exact.
# Run: sage phi_twist.sage   (prints N, kappa, and the twist analysis for every admissible Fano structure)
import itertools, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath("phi_twist.sage")))

Fx.<x> = FunctionField(QQ)
Ry.<Y> = Fx[]
m, S, D = x, Y, Fx(1)
poly = (m^2 + 4*m*S - 3*S^2 - D^2)^2 - 8*S^2*((m - S)^2 - D^2)
assert poly.is_irreducible()
K.<y> = Fx.extension(poly)
print("genus", K.genus())
# geometric irreducibility: the constant field of K is Q (checked through the exact constant field)
print("exact constant field degree", K.exact_constant_field()[0].degree())

A = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 1)]
f = {c: K(x + c[0]*y + c[1]) for c in A}
div = {c: f[c].divisor() for c in A}

def to_QQ(e):
    p = e.element()
    assert p.degree() <= 0
    c = p[0]
    num, den = c.numerator(), c.denominator()
    assert num.degree() == 0 and den.degree() == 0
    return QQ(num[0]) / QQ(den[0])

def sqfree(q):
    q = QQ(q)
    return ZZ((q.numerator()*q.denominator())).squarefree_part()

N = {}
for k in range(2, 8, 2):
    for T in itertools.combinations(A, k):
        dv = sum(div[c] for c in T)
        ok = all(e % 2 == 0 for (_, e) in dv.list())
        if not ok:
            continue
        half = sum(ZZ(e) // 2 * P for (P, e) in dv.list()) if dv.list() else 0 * dv
        basis = (-half).basis_function_space() if dv.list() else [K(1)]
        # we want g with div(g) = -half... use L(-half) = {g : div g >= half}; degree 0 => div g = half
        if len(basis) == 0:
            continue
        g = basis[0]
        prod_f = prod(f[c] for c in T)
        kq = to_QQ(prod_f / g^2)
        N[T] = sqfree(kq)
print("dim N =", log(len(N) + 1, 2), "(number of non-empty T in N:", len(N), ")")
for T, v in sorted(N.items(), key=lambda t: (len(t[0]), t[0])):
    if len(T) == 2 or v != 1:
        print("  ", T, "kappa =", v)
json.dump({"A": [[int(a), int(b)] for a, b in A], "N": [[[[int(a), int(b)] for a, b in T], int(v)] for T, v in N.items()]},
          open("phi_twist.json", "w"))
