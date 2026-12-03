"""Exact curve equations, normalisation parity, square classes and dual conics."""
from itertools import combinations, product

from sympy import I, Matrix, Poly, cancel, factor, symbols

t = symbols("t")


def R(x):
    return (x*x+1)**2/(4*x*(x*x-1))


def square_class(f):
    n, d = cancel(f).as_numer_denom()
    _, F0 = Poly(n, t).factor_list()
    _, F1 = Poly(d, t).factor_list()
    odd = frozenset(q.monic().as_expr() for q, e in F0 + F1 if e % 2)
    inf = (Poly(n, t).degree() - Poly(d, t).degree()) % 2
    # Degree of every irreducible in the product counts geometric roots.
    return Poly(n, t).LC()/Poly(d, t).LC(), odd | ({"infinity"} if inf else set())


def branch_data(cells):
    parity = [square_class(c/cells[0])[1] for c in cells[1:]]
    span = {frozenset()}
    for v in parity:
        span |= {w ^ v for w in span}
    places = set().union(*parity)
    return sum(1 if p == "infinity" else Poly(p, t).degree() for p in places), len(span).bit_length()-1


def H(x, j):
    return x*x + 2*j*x + 1 - 2*j*j


def layout(m, S, D):
    return [m+S, m-S-D, m+D, m-S+D, m, m+S-D, m-D, m+S+D, m-S]


def audit_curves():
    X = R(t)
    Z = -R(X)
    kappa = 4*t*(t*t-1)
    A = [H(t, j) for j in (-1, 0, 1)]
    L = kappa**2/(2*A[0]*A[1]*A[2])
    for j in (-1, 0, 1):
        assert cancel(kappa*(X+j)-H(t, j)**2) == 0
        assert cancel(kappa*(Z+j)+(L*H(X, -j))**2) == 0
    assert cancel(kappa*(2*X-Z)-(L*(3*X*X-1))**2) == 0
    m, S, D = X, X-Z, 1
    assert cancel(D**4 + 4*D**2*S*m - 2*D**2*m**2 - 4*S*m**3 + 5*m**4) == 0
    board = [70**2 * cancel(kappa*f).subs(t, 2) for f in layout(m, S, D)]
    roots = {0: 1299, 1: 1249*I, 2: 490, 3: 1151*I, 4: 350, 6: 70, 8: 1201*I}
    assert all(r*r == board[k] for k, r in roots.items())
    assert board[5] == 1569801 and board[7] == 1805001
    lines = [(a,a+1,a+2) for a in (0,3,6)] + [(a,a+3,a+6) for a in (0,1,2)] + [(0,4,8),(2,4,6)]
    assert {sum(board[k] for k in line) for line in lines} == {367500}
    assert len(set(board)) == 9 and all(board)
    for k, name, X, Z, F, a, b, q, constant in [
        ("A1", "line", t, -t, 3*t-1, 0, 5, t-1, -1),
        ("A2", "line", t, -t, 3*t, 0, 5, t-1, -1),
        ("A7", "conic plus", t, 1/t, (t+1/t)/2-1, 1, 6, (t-1)/2, 2),
        ("A8", "conic minus", t, -1/t, (t-1/t)/2, 1, 4, 1, -1),
        ("A1", "conic mixed", t, (t-1)/(t+1), 2*t-(t-1)/(t+1)-1, 2, 3, 1, -2),
        ("A2", "quartic", t, -R(t), 2*t+R(t), 3, 6,
         (t*t+2*t-1)*(3*t*t-1)/(4*t*(t*t-1)), -1),
        ("A2", "quintic", 1/R(t), t, 2/R(t)-t, 0, 2,
         (t**4-6*t*t+1)/(t*t+1)**2, -1),
    ]:
        cells = [X-1, X, X+1, Z-1, Z, Z+1, F]
        assert cancel(cells[a]*cells[b]-constant*q*q) == 0
        B = branch_data(cells)
        expected = (3, 2) if k == "A2" and name in ("line", "quartic") else (4, 3)
        assert B[0] == expected[0]
        if name in ("quartic", "quintic"):
            assert B == expected
        print(k, name, "branch points/rank", B, "obstructing coefficient", constant)
    assert cancel(2*(I*(1-t*t)/(2*t))*t + I*(t*t-1)) == 0


def audit_dual_conics():
    grid = set(product((-1, 0, 1), repeat=2))
    q1 = {(a, b) for a, b in grid if a != -b}
    q2 = {(a, b) for a, b in grid if a != b}
    parallel_pairs = [{p for p in grid if p[k] in pair} for k in (0, 1)
                      for pair in combinations((-1, 0, 1), 2)]
    recorded_smooth = []
    recorded_split = []
    for six in combinations(sorted(grid), 6):
        system = Matrix([[1, a, b, a*a, a*b, b*b] for a, b in six])
        kernel = system.nullspace()
        if kernel:
            assert len(kernel) == 1
            g, d, e, a, b, c = kernel[0]
            Q = Matrix([[2*g, d, e], [d, 2*a, b], [e, b, 2*c]])
            (recorded_smooth if Q.det() else recorded_split).append(set(six))
    assert len(recorded_smooth) == 2 and q1 in recorded_smooth and q2 in recorded_smooth
    assert len(recorded_split) == 6 and all(q in parallel_pairs for q in recorded_split)
    assert {(a-b, a) for a, b in q1} == q1
    A = Matrix([[-2, 0, 0], [0, 2, -1], [0, -1, 2]])
    m, S, D = symbols("m S D")
    plane = Matrix([m, S, D])
    assert factor((plane.T*A.adjugate()*plane)[0] + (4*(S*S+S*D+D*D)-3*m*m)) == 0
    print("84 six-sets: two smooth conics and six split conics")


if __name__ == "__main__":
    audit_curves()
    audit_dual_conics()
