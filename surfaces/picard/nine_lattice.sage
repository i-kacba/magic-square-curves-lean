# Explicit curves spanning NS(X~_9) (x) Q, character by character (NINE.md, section N9).
#
# For every even subset T of the nine cells, the T-piece of NS(X~_9) (x) Q is the anti-invariant
# algebraic part of the double cover W_T (Theorem E3).  It is spanned here by
#   * the node differences n_p = E_p^+ - E_p^- for the triple points p disjoint from T
#     (n_p^2 = -2, mutually orthogonal), and
#   * the split classes delta^T_C of plane curves C with T in W_C (lines through two crossing points,
#     the nine branch lines, the split conics of every six-cell type transported to all six-subsets,
#     and the circle m^2 = S^2 + D^2 and the conics m^2 = S^2 - 3D^2, m^2 = D^2 - 3S^2 for the 8c character),
# with the intersection rules of Lemma K3 / L1 (pairs flagged by the rules are dropped) and
#   delta_C . n_p = 2 sign_T(C, p) if C passes through p transversally to the lines of T_p, else 0.
# The rank of each piece is compared with its algebraic dimension:
#   |T| = 0: 9;  |T| = 2: #0;  |T| = 4: #0 + 1 - #3;  |T| = 6: #0 + a(K3 type);  |T| = 8: 0 (8a, 8b), 3 (8c).
# Usage: sage nine_lattice.sage 9a   -> nine_lattice.json
import json, os, sys
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
src = open(os.path.join(HERE, 'xa_lattice.sage')).read()
cut = src.index('# ------------------------------------------------------------------ node curves')
exec(preparse(src[:cut]))
from grid import bremner_label, canon

# the 8c-character curves (and their board images)
extra = [m^2 - S^2 - D^2, m^2 - S^2 + 3 * D^2, m^2 - D^2 + 3 * S^2]
for F in extra:
    F = R(F) / R(F).lc()
    if F not in seen:
        seen.add(F)
        curves.append(Curve(F, str(F)))
print('curves', len(curves), f'{time.time() - t_start:.0f}s', flush=True)

RHO = {'I': 19, 'II': 20, 'III': 20, 'IV': 20, 'V': 20, 'VI': 20, 'VII': 19, 'VIII': 18,
       'IX': 18, 'X': 19, 'XI': 19, 'XII': 19, 'XIII': 20, 'XIV': 19, 'XV': 18, 'XVI': 19}
conf = load_configurations()
oct_name = {canon(set(v)): k for k, v in conf.items() if len(v) == 8}
OCT_ALG = {'8a': 0, '8b': 0, '8c': 3}


def expected(T):
    k = [len(T & t) for t in TRIP]
    n0, n3 = k.count(0), k.count(3)
    if len(T) == 2:
        return n0
    if len(T) == 4:
        return n0 + 1 - n3
    if len(T) == 6:
        return n0 + RHO[bremner_label(set(T))] - 16 - n3
    return n0 + OCT_ALG[oct_name[canon(set(T))]]


SQ = {}
def sqrt_l(d, p):
    k_ = (d, tuple(p))
    if k_ not in SQ:
        SQ[k_] = QQbar(LF[d](*p)).sqrt()
    return SQ[k_]


def node_pair(C, T, t):
    """delta^T_C . n_p for the triple point t (T n t empty); None if not decided by the rules."""
    if t not in C.trip_on:
        return 0
    p = TRIP_PT[t]
    if any(a != C.branch and prop(tangent(C.F, p), vector(QQbar, coeffs(LF[a]))) for a in t):
        return None
    pv = vector(QQbar, p)
    sg = C.y(T, pv) / prod([sqrt_l(d, p) for d in T], QQbar(1))
    assert sg in (1, -1)
    return 2 * ZZ(sg)


pair_cache = {}
def pdata(i, j):
    if (i, j) not in pair_cache:
        pair_cache[(i, j)] = pair_data(curves[i], curves[j])
    return pair_cache[(i, j)]


total = 9
rows = []
short = []
for T in EVEN:
    nodesT = [t for t in TRIP if not (t & T)]
    idx = [ci for ci, C in enumerate(curves) if T in C.W]
    exp = expected(T)
    # drop curves involved in flagged pairs for this T, and curves tangent at a node
    bad = set()
    npair = {}
    for ci in idx:
        for t in nodesT:
            v = node_pair(curves[ci], T, t)
            if v is None:
                bad.add(ci)
            npair[(ci, t)] = v
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            res, flags = pdata(idx[a], idx[b])
            if T in flags:
                bad.add(idx[b])
    use = [ci for ci in idx if ci not in bad]
    n = len(nodesT) + len(use)
    G = matrix(QQ, n, n)
    for a in range(len(nodesT)):
        G[a, a] = -2
    off = len(nodesT)
    for a, ci in enumerate(use):
        G[off + a, off + a] = delta_self(curves[ci], T)
        for b, t in enumerate(nodesT):
            G[off + a, b] = G[b, off + a] = npair[(ci, t)]
        for b in range(a + 1, len(use)):
            cj = use[b]
            res, flags = pdata(min(ci, cj), max(ci, cj))
            G[off + a, off + b] = G[off + b, off + a] = res[T]
    rk = G.rank() if n else 0
    negdef = (-G).is_positive_semidefinite() if n else True
    total += rk
    rec = {'T': sorted(int(c) for c in T), 'expected': int(exp), 'rank': int(rk),
           'curves': [curves[ci].label for ci in use], 'neg_semidef': bool(negdef)}
    if len(T) == 8 and exp > 0:
        rec['gram'] = [[int(v) for v in r] for r in G.rows()]
        rec['galois_sqrt'] = [str(curves[ci].c[T]) for ci in use]
        print('eight-line character', sorted(T), 'curves', rec['curves'], 'Gram', G.rows(),
              'sqrt classes', rec['galois_sqrt'])
    rows.append(rec)
    if rk != exp or not negdef:
        short.append((sorted(T), rk, exp, negdef))
print('rank of the explicit system on X~_9:', total, '(rho = 426)')
print('characters below their algebraic dimension or not negative semidefinite:', short)
json.dump({'total_rank': int(total), 'characters': rows, 'short': [[a, int(b), int(c), bool(d)] for a, b, c, d in short]},
          open(os.path.join(HERE, 'nine_lattice.json'), 'w'), indent=1)
