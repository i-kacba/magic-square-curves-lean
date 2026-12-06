# Independent checks of R3 (Aebi consequence), R4 (families, quintic), and the controls.
# Exact arithmetic throughout.  Run: sage r3_r4.sage
from itertools import combinations

def omega(n): return len(ZZ(n).prime_factors())
def is_sq(n): return n >= 0 and ZZ(n).is_square()

print("=== R3: primitive triangles with omega(area) <= 3, m <= 4000 (sanity; the proof is elementary)")
small = []
for m in range(2, 4001):
    for k in range(1, m):
        if (m + k) % 2 == 1 and gcd(m, k) == 1:
            A = ZZ(m*k*(m-k)*(m+k))
            # four pairwise coprime factors; omega(A) <= 3 forces k = 1 or m-k = 1
            if k != 1 and m - k != 1: continue
            if omega(A) <= 3: small.append((m, k, A, A.squarefree_part()))
print(small)
assert sorted(t[2] for t in small) == [6, 30, 60, 84, 180, 504, 1224]
assert len({t[3] for t in small}) == 7
# Brute check without the k=1 / m-k=1 shortcut for m <= 400
cnt = [(m,k) for m in range(2,401) for k in range(1,m) if (m+k)%2==1 and gcd(m,k)==1 and omega(m*k*(m-k)*(m+k))<=3]
assert len(cnt) == 7, cnt

print("=== R3: progressions of squares by difference d <= 10^9 (via triangles); multiplicity vs omega(d)")
LIM = 10^9
prog = {}
for m in range(2, 200):
    for k in range(1, m):
        if (m + k) % 2 == 0 or gcd(m, k) != 1: continue
        A = m*k*(m-k)*(m+k)
        if 4*A > LIM: continue
        l1, l2, c = 2*m*k, m*m-k*k, m*m+k*k
        g = 1
        while 4*A*g*g <= LIM:
            d = 4*A*g*g
            prog.setdefault(d, []).append((g*abs(l1-l2), g*c, g*(l1+l2)))
            g += 1
# completeness: m*k*(m-k)*(m+k) >= m-1 ... for m >= 200, A >= 199*1*198*... > LIM/4 for k=1: A=m(m^2-1) ~ 8e6 > 2.5e8? no
# so extend: k=1 needs m(m^2-1) <= 2.5e8 -> m <= 630; handle generally:
prog = {}
for m in range(2, 700):
    for k in range(1, m):
        if (m + k) % 2 == 0 or gcd(m, k) != 1: continue
        A = m*k*(m-k)*(m+k)
        if 4*A > LIM: continue
        l1, l2, c = 2*m*k, m*m-k*k, m*m+k*k
        g = 1
        while 4*A*g*g <= LIM:
            d = 4*A*g*g
            r, s, t = g*abs(l1-l2), g*c, g*(l1+l2)
            assert s*s - r*r == d == t*t - s*s
            prog.setdefault(d, []).append((r, s, t))
            g += 1
multi = {d: v for d, v in prog.items() if len(v) >= 2}
bad = [d for d in multi if omega(d) <= 3]
print("differences <= 1e9 carrying >= 2 progressions:", len(multi), " of them with omega(d) <= 3:", len(bad))
assert not bad
m4 = sorted(d for d in multi if omega(d) == 4)
print("least such d with omega = 4:", m4[:5], "-> 840 progressions", sorted(prog[840]))
three = sorted(d for d, v in prog.items() if len(v) >= 3)
print("least d <= 1e9 carrying >= 3 progressions:", three[:5], "omega:", [omega(d) for d in three[:5]],
      "factor:", [factor(d) for d in three[:3]])
print("min omega among d carrying >= 3 progressions:", min(omega(d) for d in three))

print("=== Controls")
def board(m, S, D):
    return [[m + i*S + j*D for j in (-1, 0, 1)] for i in (-1, 0, 1)]
# Bremner seven-square board
m, S, D = 425^2, -41496, 138600
Bm = board(m, S, D)
print("Bremner board (rows i=-1,0,1; columns j=-1,0,1):", Bm)
print("  squares:", [[is_sq(x) for x in r] for r in Bm])
print("  |S| =", factor(abs(S)), " omega", omega(S), "; |D| =", factor(D), " omega", omega(D))
print("  full D-progressions (rows):", [r for r in Bm if all(is_sq(x) for x in r)])
cols = [[Bm[i][j] for i in range(3)] for j in range(3)]
print("  full S-progressions (columns):", [c for c in cols if all(is_sq(x) for x in c)])
# K-board over Q(sqrt17, sqrt321)
Pt.<tt> = QQ[]
K.<s17, s321> = NumberField([tt^2 - 17, tt^2 - 321])
m, S, D = 425, 304, 104
Kb = board(m, S, D)
print("K-board entries:", Kb)
print("  squares in K:", all(K(x).is_square() for r in Kb for x in r), " squares in Q:", [[is_sq(x) for x in r] for r in Kb])
print("  S =", factor(S), "omega", omega(S), "; D =", factor(D), "omega", omega(D),
      "; both 19-smooth:", max(ZZ(S).prime_factors()) <= 19 and max(ZZ(D).prime_factors()) <= 19)

print("=== R4(i): retraction family N_n")
R.<x, y, z> = QQ[]
# the orbit of (3,1,1) lies on the conic x = y + 2z, y^2 + 2yz - 2z^2 = 1 (both preserved)
inv1 = x - y - 2*z
inv2 = y^2 + 2*y*z - 2*z^2 - 1
I = R.ideal([inv1, inv2])
assert inv1(x=3, y=1, z=1) == 0 and inv2(x=3, y=1, z=1) == 0
for (lhs, rhs) in (((x^2 + y^2*z^2 - 6*z^2), (y*z + 1)^2), ((x^2*z^2 + y^2 - 6*z^2), (x*z - 1)^2)):
    assert (lhs - rhs) in I
print("  the paper's two square identities hold on the invariant conic")
N = matrix(R, [[(x*y - z)^2, (x*z + y)^2, (y*z + 1)^2],
               [(x + y*z)^2, 4*z^4 - z^2 + 1, (x*z - y)^2],
               [(x*z - 1)^2, (y*z - x)^2, (x*y + z)^2]])
def linesums(M):
    rows = [sum(M[i]) for i in range(3)]
    cols = [sum(M[i][j] for i in range(3)) for j in range(3)]
    return rows + cols + [M[0][0] + M[1][1] + M[2][2], M[0][2] + M[1][1] + M[2][0]]
L = linesums(N)
target = 3*(4*z^4 + 3*z^2 + 1)
print("  seven line sums = 3(4z^4+3z^2+1) modulo the two recurrence invariants:",
      all((l - target) in I for l in L[:7]), "; antidiagonal = 3(4z^4-z^2+1):", (L[7] - 3*(4*z^4 - z^2 + 1)) in I)
# invariants preserved by the recurrence
xs, ys, zs = 3*x + 2*z, x, x + z
print("  invariants preserved:", inv1(x=xs, y=ys, z=zs) in I, inv2(x=xs, y=ys, z=zs) in I)
X, Y, Z = 3, 1, 1
for n in range(1, 41):
    X, Y, Z = 3*X + 2*Z, X, X + Z
    Mn = [[ZZ(N[i][j](x=X, y=Y, z=Z)) for j in range(3)] for i in range(3)]
    ent = [v for r in Mn for v in r]
    ls = linesums(Mn)
    assert len(set(ent)) == 9 and min(ent) > 0
    assert sum(is_sq(v) for v in ent) == 8 and not is_sq(Mn[1][1])
    assert len(set(ls[:7])) == 1 and ls[7] != ls[0] and ls[0] - ls[7] == 12*Z^2
    roots = [isqrt(v) for v in ent if is_sq(v)]
    g = gcd(roots)
    if n % 2 == 1: assert g == 1
    if n <= 4: print("  n=%d (x,y,z)=(%d,%d,%d) gcd(roots)=%d sum=%d defect=%d" % (n, X, Y, Z, g, ls[0], ls[0]-ls[7]))
print("  n = 1..40: eight distinct positive squares + nonsquare centre, seven equal lines, defect 12 z^2; odd n root-primitive: OK")

print("=== R4(ii): least pair-closing shift (complete divisor classification, n = 1..6)")
def carrier_antidiag(X, Y, Z):
    E = 4*Z^4 + 5*Z^2 + 1
    t0 = 6*Z^2
    C = (Y*Z + 1)^2 + t0; G = (X*Z - 1)^2 + t0; Em = 4*Z^4 - Z^2 + 1 + t0
    return C, Em, G
X, Y, Z = 3, 1, 1
for n in range(1, 7):
    X, Y, Z = 3*X + 2*Z, X, X + Z
    C, E2, G = carrier_antidiag(X, Y, Z)
    assert E2 - C == G - E2
    Dl = E2 - C
    shifts = set()
    for (lo, hi, Dv) in ((C, E2, Dl), (E2, G, Dl), (C, G, 2*Dl)):
        for d in divisors(Dv):
            e = Dv // d
            if d < e and (d - e) % 2 == 0:
                u = (e - d) // 2
                t = lo - u^2
                if 0 < t < C:
                    assert is_sq(hi - t)
                    shifts.add(t)
    tmin = min(shifts)
    print("  n=%d z=%d  (C,E,G)=(%d,%d,%d)  closing shifts=%d  least=%d  6z^2=%d" % (n, Z, C, E2, G, len(shifts), tmin, 6*Z^2))
    assert tmin == (9 if n == 1 else 6*Z^2)

print("=== R4(iii): bridge array")
Mb = [[7081, 2209, 1], [529, 841, 7921], [1681, 6241, 1369]]
print("  line sums:", linesums(Mb), " squares:", [[is_sq(v) for v in r] for r in Mb])
# bridge completion classification for delta = 840
comp = []
for u in divisors(1680):
    v = 1680 // u
    if u < v and (u - v) % 2 == 0:
        b, c = (v - u)//2, (v + u)//2
        n2 = (47^2 + b^2)
        if n2 % 2 == 0 and is_sq(n2 // 2): comp.append((b, isqrt(n2//2), c))
print("  completions (b,n,c) of bridge (23,37,47):", comp)

print("=== R4(iv): orbit lift on E: y^2 = x^3 - 840^2 x")
E = EllipticCurve([-840^2, 0])
Q = E(1960, 78400); P = 2*Q
assert P == E(841, -1189)
print("  rank (PARI ellrank via Sage):", E.rank(only_use_mwrank=False) if False else "skipped", " P order:", P.order())
M0 = [[7081, 2209, 3385], [529, 4225, 7921], [5065, 6241, 1369]]
assert len(set(linesums(M0))) == 1
adm = []; built = 0; seen = set()
Pm = E(0)
NMAX = 400
for mm in range(1, NMAX + 1):
    Pm = Pm + P
    xR = Pm[0]
    if 840 < xR < 4225:
        rts = [sqrt(xR - 840), sqrt(xR), sqrt(xR + 840)]
        assert all(r in QQ for r in rts)
        rts = [QQ(r) for r in rts]
        if any(r in (23, 37, 47, 79, 89) for r in rts): continue
        adm.append(mm)
        if built < 25:
            lam = lcm([r.denominator() for r in rts])
            Mx = [[lam^2 * v for v in r] for r in M0]
            tau = lam^2 * (4225 - xR)
            for (i, j) in ((0, 2), (1, 1), (2, 0)): Mx[i][j] -= tau
            Mx = [[ZZ(v) for v in r] for r in Mx]
            ent = [v for r in Mx for v in r]; ls = linesums(Mx)
            assert len(set(ent)) == 9 and min(ent) > 0 and sum(is_sq(v) for v in ent) == 8
            assert not is_sq(Mx[0][0]) and len(set(ls[:7])) == 1 and ls[7] != ls[0]
            assert gcd(ent) == 1
            key = xR
            assert key not in seen; seen.add(key)
            built += 1
print("  admissible indices among 1..%d: %d (fraction %.4f); first: %s" % (NMAX, len(adm), len(adm)/NMAX, adm[:12]))
print("  first 25 lifts: (8,7), entry-primitive, distinct centres: OK")
import mpmath
mpmath.mp.dps = 30
f = lambda t: 1/mpmath.sqrt(1 - t^4)
lo = mpmath.sqrt(mpmath.mpf(840)/4225)
delta = mpmath.quad(f, [lo, 1]) / mpmath.quad(f, [0, 1])
delta2 = 1 - mpmath.betainc(mpmath.mpf(1)/4, mpmath.mpf(1)/2, 0, (mpmath.mpf(840)/4225)^2, regularized=True)
print("  delta (quadrature) =", delta, " (incomplete beta) =", delta2)

print("=== R4 surface: quintic and Galois group")
Ra.<a, b, r> = QQ[]
c = 2*a - b
Qr = c*(1 - r^2)^2 - (b - a*r)*(a - b*r) - r*(1 - r^2)^2
s_ = (b - a*r)/(1 - r^2); w_ = (a - b*r)/(1 - r^2)
# consistency: a = r s + w, b = r w + s, c = s w + r on Q(r)=0
num = (s_*w_ + r - c).numerator()
print("  c - (sw + r) vanishes exactly on Q(r)=0:", (num * 1).factor())
Rr.<T> = QQ[]
q = -T^5 + 49*T^4 + 2*T^3 - 123*T^2 + 625*T + 24
assert q == Qr(a=25, b=1, r=T)
print("  specialisation (A,B,C)=(5,1,7):", q, " irreducible:", q.is_irreducible(), " disc:", q.discriminant())
print("  mod 7:", q.change_ring(GF(7)).factor(), " | mod 29 degrees:", sorted(f.degree() for f, e in q.change_ring(GF(29)).factor()))
print("  Galois group (PARI polgalois):", pari(q).polgalois())
# F irreducibility and the general surface equation in R,S,W
Rs.<RR, SS, WW> = QQ[]
F = 2*RR^2*SS^2 - (1 + WW^2)*(RR^2 + SS^2) + 2*WW^2
print("  F factorisation over Q:", F.factor())
