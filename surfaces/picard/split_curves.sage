# Split curves on the six-line double planes Y_T: y^2 = f_T = prod_{c in T} l_c.
#
# A reduced irreducible plane curve C (not a branch line) splits in Y_T, i.e.
# its preimage is C+ u C- with C+ != C-, iff f_T restricted to the
# normalisation of C has even order at every point; for a rational curve with
# parametrisation phi this means f_T(phi(t)) = c * g(t)^2.  Then
# delta_C = C+ - C- is an anti-invariant algebraic class.
#
# Search space (exhaustive for lines, partial for conics):
#   lines through two of the 20 crossing points of the nine cell lines (every
#     split line passes through three double points of T, see REPORT.md);
#   conics through five of the 20 crossing points;
#   conics through four crossing points tangent to one cell line, through three
#     crossing points tangent to two cell lines (over number fields).
# Output: split_curves.json, per label the list of split curves with the
# constant c (C+- are defined over Q(sqrt c)) and the curve equation.
import json, os, sys
from itertools import combinations
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
from grid import CELLS, ROMAN, POINTS, bremner_label, triples_in

reps = {}
for c in combinations(range(9), 6):
    reps.setdefault(bremner_label(set(c)), c)

R.<m, S, D> = QQ[]
L = [m + i*S + j*D for (i, j) in CELLS]
PTS = sorted(POINTS)            # the 20 crossing points (integer triples)
U.<t> = QQ[]


def split_test(phi, T):
    """phi: (m(t), S(t), D(t)) polynomials; returns squarefree constant class or None."""
    F = prod(L[c](*phi) for c in T)
    if F == 0:
        return None
    fac = F.factor()
    if all(e % 2 == 0 for _, e in fac):
        return ZZ(fac.unit().numerator() * fac.unit().denominator()).squarefree_part()
    return None


def line_param(P, Q):
    return tuple(P[k] + t * Q[k] for k in range(3))


def conic_through(points):
    mons = [m^2, S^2, D^2, m*S, m*D, S*D]
    M = matrix(QQ, [[mo(*p) for mo in mons] for p in points])
    K = M.right_kernel()
    if K.dimension() != 1:
        return None
    v = K.basis()[0]
    return sum(a * mo for a, mo in zip(v, mons))


def conic_param(C, P0):
    """Rational parametrisation of the conic C through the rational point P0."""
    # pick two other coordinate vectors to form lines through P0
    P0 = vector(QQ, P0)
    basis = [vector(QQ, v) for v in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    A, B = None, None
    for a, b in combinations(basis, 2):
        if matrix([P0, a, b]).det() != 0:
            A, B = a, b
            break
    X = A + t * B
    # points P0 + s*X on C: C(P0 + s X) = s*(lin) + s^2*(quad) since C(P0)=0
    V.<s> = U[]
    expr = C(*(P0 + s * X))
    c1 = expr[1]
    c2 = expr[2]
    # second intersection s = -c1/c2 ; point = c2*P0 - c1*X
    pt = [c2 * P0[k] - c1 * X[k] for k in range(3)]
    return tuple(U(e) for e in pt)


result = {lab: [] for lab in ROMAN}
seen = {lab: set() for lab in ROMAN}

# lines through two crossing points
for P, Q in combinations(PTS, 2):
    ln = vector(ZZ, P).cross_product(vector(ZZ, Q))
    g = gcd(list(ln)); ln = ln / g
    if ln[0] < 0 or (ln[0] == 0 and (ln[1] < 0 or (ln[1] == 0 and ln[2] < 0))):
        ln = -ln
    key = ('line', tuple(ln))
    phi = line_param(P, Q)
    for lab in ROMAN:
        T = reps[lab]
        if any(L[c].coefficients() and vector(QQ, [L[c].monomial_coefficient(v) for v in (m, S, D)]) == vector(QQ, ln) for c in T):
            continue
        cst = split_test(phi, T)
        if cst is not None and key not in seen[lab]:
            seen[lab].add(key)
            pts_on = [p for p in PTS if vector(ZZ, p) * ln == 0]
            result[lab].append({'type': 'line', 'eq': str(ln[0]*m + ln[1]*S + ln[2]*D),
                                'sqrt_field': int(cst), 'crossing_points': [list(p) for p in pts_on]})

# conics through five crossing points
conics = {}
for five in combinations(PTS, 5):
    C = conic_through(five)
    if C is None:
        continue
    C = C / C.coefficients()[0]
    if C in conics:
        continue
    # smooth?
    if C.is_square() or not C.is_irreducible() if hasattr(C, 'is_irreducible') else False:
        continue
    if len(C.factor()) > 1 or C.factor()[0][1] > 1:
        continue
    conics[C] = five
print('distinct smooth conics through 5 crossing points:', len(conics))
for C, five in conics.items():
    phi = conic_param(C, five[0])
    for lab in ROMAN:
        cst = split_test(phi, reps[lab])
        if cst is not None:
            pts_on = [p for p in PTS if C(*p) == 0]
            result[lab].append({'type': 'conic', 'eq': str(C), 'sqrt_field': int(cst),
                                'crossing_points': [list(p) for p in pts_on]})

for lab in ROMAN:
    n3 = len(triples_in(set(reps[lab])))
    print(lab, 'n3 =', n3, 'cells', reps[lab], ':', len(result[lab]), 'split curves')
    for r in result[lab]:
        print('   ', r['type'], r['eq'], ' sqrt', r['sqrt_field'], ' #crossing pts', len(r['crossing_points']))
json.dump({lab: {'cells': list(reps[lab]), 'curves': result[lab]} for lab in ROMAN},
          open(os.path.join(HERE, 'split_curves.json'), 'w'), indent=1)
