"""Fast (floating-point) version of Part A of graphs.sage: bidegree-(1,1) curves (graphs of Moebius maps
u2 = mu(u1)) with lifts of genus <= 1 on the hourglass surface, and their plane images (hourglass track).

The combinatorics (which branch points go to which, matching or not, the weight) is exact once the Moebius map
is known; the maps are computed in double precision from three point assignments and identified by their values
on the branch points (all in {0, 1, w, w^2, oo} or not), so floating point only enters through comparisons with a
tolerance of 1e-9.  The plane image of each graph is found by sampling points on its preimage in the Kummer
double cover V^2 = (u1^3-1) u2 (u2^3-1) and fitting a line (SVD), then a conic if needed: computer numerics,
labelled as such; graphs.sage redoes everything exactly.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/graphs_fast.py
"""
import cmath, itertools
import numpy as np

w = cmath.exp(2j * cmath.pi / 3); z = cmath.exp(1j * cmath.pi / 3)
INF = 'oo'
B1 = [('oo', INF), ('1', 1 + 0j), ('w', w), ('w2', w * w)]
B2 = [('0', 0j), ('1', 1 + 0j), ('w', w), ('w2', w * w)]
gam1 = {'oo': (1, 0, 0), '1': (1, 1, 1), 'w': (3, 1, 0), 'w2': (3, 0, 1)}
gam2 = {'0': (3, 0, 0), '1': (3, 1, 1), 'w': (1, 1, 0), 'w2': (1, 0, 1)}
def add(a, b): return ((a[0] + b[0]) % 4, (a[1] + b[1]) % 2, (a[2] + b[2]) % 2)
def mul(k, a): return ((k * a[0]) % 4, (k * a[1]) % 2, (k * a[2]) % 2)
def order(a):
    for k in (1, 2, 4):
        if mul(k, a) == (0, 0, 0): return k
def span(gens):
    S = {(0, 0, 0)}; ch = True
    while ch:
        ch = False
        for x in list(S):
            for g in gens:
                y = add(x, g)
                if y not in S: S.add(y); ch = True
    return S

def moebius(pairs):
    rows = []
    for p, q in pairs:
        if p is INF: rows.append([1, 0, -q, 0])
        else: rows.append([p, 1, -q * p, -q])
    A = np.array(rows, dtype=complex)
    _, sv, vh = np.linalg.svd(A)
    if sv[-1] > 1e-9 * sv[0] and len(sv) == 3:
        pass
    v = vh[-1].conj()
    a, b, c, d = v
    if abs(a * d - b * c) < 1e-9: return None
    return (a, b, c, d)
def app(M, x):
    a, b, c, d = M
    if x is INF: return INF if abs(c) < 1e-12 else a / c
    den = c * x + d
    return INF if abs(den) < 1e-12 else (a * x + b) / den
def inv(M):
    a, b, c, d = M
    return (d, -b, -c, a)
def which(x, B):
    for n, v in B:
        if (x is INF and v is INF) or (x is not INF and v is not INF and abs(x - v) < 1e-9):
            return n
    return None
def norm(M):
    a, b, c, d = M
    k = next(x for x in (a, b, c, d) if abs(x) > 1e-9)
    return tuple(np.round(np.array([a, b, c, d]) / k, 9))

maps = {}
for src in itertools.combinations(B1, 3):
    for tgt in itertools.permutations(B2, 3):
        M = moebius([(p[1], q[1]) for p, q in zip(src, tgt)])
        if M is None: continue
        key = norm(M)
        if key not in maps: maps[key] = M

def plane_point(u1, u2, sign=1):
    t0 = u1**2 * u2 - 2 * u1 * u2**2 + 1
    t2 = -(u1**2 * u2**2 + u1 - 2 * u2)
    V = sign * cmath.sqrt((u1**3 - 1) * u2 * (u2**3 - 1))
    t1 = -2 * V
    return np.array([t1, z**2 * t0 - z * t2, -z * t0 + z**2 * t2])

rng = np.random.default_rng(1)
results = []
for key, M in maps.items():
    pts = []
    k = km = 0
    for n, b in B1:
        img = app(M, b); tn = which(img, B2)
        if tn is not None:
            m = add(gam1[n], gam2[tn]); k += 1
            if m == (0, 0, 0): km += 1
            pts.append(('cross', n, tn, m))
        else:
            pts.append(('u1', n, None, gam1[n]))
    Mi = inv(M)
    for n, b in B2:
        pre = app(Mi, b)
        if which(pre, B1) is None:
            pts.append(('u2', None, n, gam2[n]))
    br = [p for p in pts if p[3] != (0, 0, 0)]
    wt = sum(1 - 1 / order(p[3]) for p in br)
    if wt > 2 + 1e-9: continue
    gd = len(span([p[3] for p in br]))
    g = 1 + gd * (wt - 2) / 2
    # plane image: sample
    X = []
    for _ in range(40):
        u1 = complex(rng.normal(), rng.normal())
        u2 = app(M, u1)
        X.append(plane_point(u1, u2, 1)); X.append(plane_point(u1, u2, -1))
    X = np.array(X); X = X / np.linalg.norm(X, axis=1, keepdims=True)
    _, sv, vh = np.linalg.svd(X)
    if sv[-1] / sv[0] < 1e-8:
        line = vh[-1].conj(); line = line / line[np.argmax(abs(line))]
        image = "line " + " + ".join(f"({c:.6f})*{v}" for c, v in zip(line, ("m", "S", "D")))
    else:
        Q = np.array([[x[0]**2, x[1]**2, x[2]**2, x[0]*x[1], x[0]*x[2], x[1]*x[2]] for x in X])
        _, sv2, vh2 = np.linalg.svd(Q)
        if sv2[-1] / sv2[0] < 1e-8:
            c = vh2[-1].conj(); c = c / c[np.argmax(abs(c))]
            image = "conic " + str(np.round(c, 6))
        else:
            image = "degree > 2"
    results.append((wt, g, k, km, pts, image, M))

print("Moebius maps sending >= 3 branch values of u1 into those of u2:", len(maps))
print("graphs with lift genus <= 1:", len(results))
for wt, g, k, km, pts, image, M in sorted(results, key=lambda r: (r[1], r[2], r[3])):
    desc = "; ".join(f"{p[1] or '-'}->{p[2] or '-'}" + ("" if p[3] == (0, 0, 0) else f"[{order(p[3])}]") for p in pts)
    print(f"genus {g:.0f}  weight {wt:.2f}  hits {k} (matching {km})  {desc}")
    print(f"      plane image: {image}")

# ---- plane images of higher degree: fit forms of degree 3..8 to sampled points (numerics)
from itertools import combinations_with_replacement
def monos(d):
    return [c for c in combinations_with_replacement(range(3), d)]
def fit(X, d):
    ms = monos(d)
    A = np.array([[np.prod([x[i] for i in c]) for c in ms] for x in X])
    _, sv, vh = np.linalg.svd(A)
    return sv[-1] / sv[0], vh[-1].conj(), ms
print("plane images of the genus-1 graphs (degree of the smallest fitting form, numerics):")
for wt, g, k, km, pts, image, M in results:
    if image != "degree > 2": continue
    X = []
    for _ in range(200):
        u1 = complex(rng.normal(), rng.normal()); u2 = app(M, u1)
        for s in (1, -1):
            p = plane_point(u1, u2, s); X.append(p / np.linalg.norm(p))
    X = np.array(X)
    for d in range(3, 9):
        r, v, ms = fit(X, d)
        if r < 1e-8:
            v = v / v[np.argmax(abs(v))]
            terms = [(c, ''.join('mSD'[i] for i in mono)) for c, mono in zip(v, ms) if abs(c) > 1e-7]
            print(f"   degree {d}: " + " + ".join(f"({c.real:.6f}{c.imag:+.6f}j){t}" for c, t in terms))
            break
    else:
        print("   no form of degree <= 8")
