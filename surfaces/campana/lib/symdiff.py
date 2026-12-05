"""Symmetric differentials on the nine-square surface by linear algebra in the plane.

Notation (REPORT.md, section 3).  x = (x0, x1, x2) = (m, S, D); the nine cell forms are
l_c = x0 + i*x1 + j*x2 for c = (i, j) in {-1,0,1}^2; V in P^8 is z_c^2 = l_c(x); W -> V is
the minimal resolution, E the sum of its 256 exceptional curves, h the hyperplane class of
P^8 pulled back to W.  With w = x cross dx, every eigen-section of

        S^m Omega_W ( n*h - mu*E )            (mu may be negative: poles along E)

for the character T (a subset of the cells with |T| = n mod 2) of {+-1}^9 is

        ( prod_{c in T} z_c ) * P(x; w) / prod_c l_c^{e_c},     e_c = floor((m + [c in T]) / 2),

with P bihomogeneous of degree a = sum_c e_c + (n - |T|)/2 - 2m in x and m in w, taken
modulo (x . w).  P is subject to

  (L)  along each cell line L_c, in local coordinates (f, s) with f an equation of L_c:
       the coefficient of df^k ds^(m-k) vanishes to order >= e_c - floor((k + [c in T])/2);
  (N)  at each triple point (cells P, M, Q on a grid line), with (A, B) affine coordinates
       centred there and N^(D) the part of P of degree D in (A, B): N^(D) is divisible by
       (A dB - B dA)^(k_D),  k_D = 2(e_P+e_M+e_Q) - m - |T cap {P,M,Q}| - 2D + mu,
       for every D with k_D > 0.

(L) alone describes the sections over V minus the nodes ("orbifold" sections).  Conditions
are imposed at sample points (enough of them to force polynomial identities), either
modulo a prime (numpy) or exactly over Z (Python integers, small cases).
"""
import itertools
import numpy as np

from modlin import P_DEFAULT, nullspace_mod, rank_mod, matmul_mod

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
GRID_LINES = (
    [tuple((i, j) for j in (-1, 0, 1)) for i in (-1, 0, 1)]
    + [tuple((i, j) for i in (-1, 0, 1)) for j in (-1, 0, 1)]
    + [((-1, -1), (0, 0), (1, 1)), ((-1, 1), (0, 0), (1, -1))]
)


def form(c):
    return (1, c[0], c[1])


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def triple_point(g):
    return cross(form(g[0]), form(g[2]))


def exps(d):
    return [(i, j, d - i - j) for i in range(d, -1, -1) for j in range(d - i, -1, -1)]


def standard_monomials(a, m):
    """Basis of bidegree (a, m) forms in (x; w) modulo x.w: not (x0 | x^A and w0 | w^B)."""
    xs, ws = exps(a), exps(m)
    ia, ib = [], []
    for u, A in enumerate(xs):
        for v, Bx in enumerate(ws):
            if A[0] >= 1 and Bx[0] >= 1:
                continue
            ia.append(u)
            ib.append(v)
    return xs, ws, np.array(ia, dtype=np.int64), np.array(ib, dtype=np.int64)


# ---------------------------------------------------------------------------
# characters and symmetry
# ---------------------------------------------------------------------------

def d4_images(T):
    """Images of a set of cells under the dihedral group of the grid."""
    out = set()
    for swap in (False, True):
        for si in (1, -1):
            for sj in (1, -1):
                img = []
                for (i, j) in T:
                    if swap:
                        i, j = j, i
                    img.append((si * i, sj * j))
                out.add(tuple(sorted(img)))
    return out


def character_orbits(parity):
    """Orbits of D4 on subsets T of the cells with |T| = parity mod 2: list of (rep, size)."""
    seen, orbits = set(), []
    for r in range(parity % 2, 10, 2):
        for T in itertools.combinations(CELLS, r):
            if T in seen:
                continue
            orb = d4_images(T)
            seen |= orb
            orbits.append((min(orb), len(orb)))
    return orbits


def pole_orders(m, T):
    return {c: (m + (1 if c in T else 0)) // 2 for c in CELLS}


def numerator_degree(m, n, T):
    e = pole_orders(m, T)
    twice = 2 * sum(e.values()) + (n - len(T)) - 4 * m
    assert twice % 2 == 0, "need |T| = n mod 2"
    return twice // 2


# ---------------------------------------------------------------------------
# truncated power tables (mod p with int64, or exact with Python integers)
# ---------------------------------------------------------------------------

class Ring:
    def __init__(self, p):
        self.p = p
        self.dtype = np.int64 if p else object

    def red(self, arr):
        return arr % self.p if self.p else arr

    def zeros(self, shape):
        z = np.zeros(shape, dtype=self.dtype)
        if not self.p:
            z[...] = 0
        return z

    def val(self, v):
        return int(v) % self.p if self.p else int(v)


def powers2(R, c00, c10, c01, c11, kmax, t1, t2):
    """Powers 0..kmax of c00 + c10*X + c01*Y + c11*X*Y truncated to X^<t1, Y^<t2.
    Returns an array [k, i, j]."""
    arr = R.zeros((kmax + 1, t1, t2))
    arr[0, 0, 0] = 1
    for k in range(1, kmax + 1):
        prev = arr[k - 1]
        cur = R.red(prev * c00)
        if c10 and t1 > 1:
            cur[1:, :] = R.red(cur[1:, :] + R.red(prev[:-1, :] * c10))
        if c01 and t2 > 1:
            cur[:, 1:] = R.red(cur[:, 1:] + R.red(prev[:, :-1] * c01))
        if c11 and t1 > 1 and t2 > 1:
            cur[1:, 1:] = R.red(cur[1:, 1:] + R.red(prev[:-1, :-1] * c11))
        arr[k] = cur
    return arr


def conv2(R, U, V):
    """Truncated product of batches of bivariate truncated polynomials: [n, i, j]."""
    n, t1, t2 = U.shape
    out = R.zeros((n, t1, t2))
    for i1 in range(t1):
        for j1 in range(t2):
            u = U[:, i1, j1]
            if not u.any():
                continue
            out[:, i1:, j1:] = R.red(out[:, i1:, j1:] + R.red(u[:, None, None] * V[:, :t1 - i1, :t2 - j1]))
    return out


def monomial_table(R, pw, exlist):
    """pw[v] = powers array of the v-th variable; returns [monomial, i, j]."""
    e = np.array(exlist, dtype=np.int64)
    out = pw[0][e[:, 0]]
    out = conv2(R, out, pw[1][e[:, 1]])
    out = conv2(R, out, pw[2][e[:, 2]])
    return out


# ---------------------------------------------------------------------------
# condition blocks
# ---------------------------------------------------------------------------

class Problem:
    def __init__(self, m, n, T, p=P_DEFAULT, seed=0):
        self.m, self.n, self.T = m, n, tuple(sorted(T))
        assert (len(self.T) - n) % 2 == 0
        self.R = Ring(p)
        self.p = p
        self.e = pole_orders(m, self.T)
        self.a = numerator_degree(m, n, self.T)
        self.rng = np.random.default_rng(seed)
        if self.a < 0:
            self.N0 = 0
            return
        self.xs, self.ws, self.ia, self.ib = standard_monomials(self.a, m)
        self.N0 = len(self.ia)

    def _samples(self, count):
        if self.p:
            vals = set()
            while len(vals) < count:
                vals.add(int(self.rng.integers(2, self.p - 1)))
            return sorted(vals)
        return list(range(2, 2 + count))

    def _rows(self, X, W, wanted):
        """wanted: list of (i, t): coefficient of (first var)^i (second var)^t.
        X[mon, i, 0] and W[mon, i, t].  Returns len(wanted) x N0."""
        R = self.R
        XA = X[self.ia][:, :, 0]
        WB = W[self.ib]
        out = R.zeros((len(wanted), self.N0))
        for r, (i, t) in enumerate(wanted):
            acc = R.zeros((self.N0,))
            for i1 in range(i + 1):
                acc = R.red(acc + R.red(XA[:, i1] * WB[:, i - i1, t]))
            out[r] = acc
        return out

    def line_block(self, c, wanted=None):
        """Condition (L) for the cell line L_c.  With wanted = [(i, k), ...] given, returns instead
        the rows 'coefficient of f^i df^k ds^(m-k)' at every sample point (used by lowq.py)."""
        m, a, R = self.m, self.a, self.R
        e = self.e[c]
        eps = 1 if c in self.T else 0
        if wanted is None:
            wanted = [(i, k) for k in range(m + 1) for i in range(max(0, e - (k + eps) // 2))]
        if not wanted:
            return R.zeros((0, self.N0))
        tf = max(i for i, _ in wanted) + 1
        P0, P1, vf = (-c[0], 1, 0), (-c[1], 0, 1), (1, 0, 0)
        W0, W2 = cross(P0, P1), cross(vf, P1)
        blocks = []
        for s0 in self._samples(a + m + 2):
            X0 = tuple(R.val(P0[i] + s0 * P1[i]) for i in range(3))
            W1 = cross(X0, vf)
            px = [powers2(R, X0[i], R.val(vf[i]), 0, 0, a, tf, 1) for i in range(3)]
            pw = [powers2(R, R.val(W0[i]), R.val(W2[i]), R.val(W1[i]), 0, m, tf, m + 1) for i in range(3)]
            X = monomial_table(R, px, self.xs)
            W = monomial_table(R, pw, self.ws)
            blocks.append(self._rows(X, W, wanted))
        return np.concatenate(blocks, axis=0)

    def node_block(self, g, mu=0, kmax=None):
        """Condition (N) at the triple point of the grid line g = (P, M, Q).  kmax overrides
        k_0 = 2 e_g - m - tau_g + mu (used by lowq.py, where the weights along the lines are free)."""
        m, a, R = self.m, self.a, self.R
        e = sum(self.e[c] for c in g)
        tau = sum(1 for c in g if c in self.T)
        if kmax is None:
            kmax = 2 * e - m - tau + mu
        wanted = [(D, l) for D in range(0, (kmax + 1) // 2) for l in range(min(m + 1, kmax - 2 * D))]
        if not wanted:
            return R.zeros((0, self.N0))
        tu = max(D for D, _ in wanted) + 1
        tl = max(l for _, l in wanted) + 1
        X0 = triple_point(g)
        basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        k0 = next(k for k in range(3) if X0[k] != 0)
        vA, vB = [basis[k] for k in range(3) if k != k0]
        W1 = cross(X0, vB)
        blocks = []
        for s0 in self._samples(tu + m + 2):
            d = tuple(R.val(vA[i] + s0 * vB[i]) for i in range(3))
            W0, W2 = cross(X0, d), cross(d, vB)
            px = [powers2(R, R.val(X0[i]), d[i], 0, 0, a, tu, 1) for i in range(3)]
            pw = [powers2(R, R.val(W0[i]), 0, R.val(W1[i]), R.val(W2[i]), m, tu, tl) for i in range(3)]
            X = monomial_table(R, px, self.xs)
            W = monomial_table(R, pw, self.ws)
            blocks.append(self._rows(X, W, wanted))
        return np.concatenate(blocks, axis=0)

    # -- solving -----------------------------------------------------------

    def solve(self, mus=(0,), keep_kernel=False, verbose=False, lines_only=False):
        """Dimensions of the solution spaces modulo p.

        Returns a dict with 'N0', 'a', 'orb' (after the nine line conditions) and
        'mu' -> dimension for every mu in mus (processed in increasing order)."""
        assert self.p, "solve() is the modular solver; use exact_kernel() over Q"
        res = {"m": self.m, "n": self.n, "T": list(self.T), "a": self.a, "N0": self.N0, "p": self.p}
        if self.N0 == 0:
            res["orb"] = 0
            res["mu"] = {int(mu): 0 for mu in mus}
            return res
        K = None

        def impose(K, B):
            if B.shape[0] == 0:
                return K
            B = B.astype(np.float64)
            if K is None:
                return nullspace_mod(B, self.p)[0]
            if K.shape[1] == 0:
                return K
            Nsp = nullspace_mod(matmul_mod(B, K, self.p), self.p)[0]
            return matmul_mod(K, Nsp, self.p)

        for c in CELLS:
            K = impose(K, self.line_block(c))
            if verbose:
                print("  line", c, "->", self.N0 if K is None else K.shape[1], flush=True)
        if K is None:
            K = np.eye(self.N0)
        res["orb"] = int(K.shape[1])
        res["mu"] = {}
        if not lines_only:
            for mu in sorted(mus):
                for g in GRID_LINES:
                    K = impose(K, self.node_block(g, mu))
                res["mu"][int(mu)] = int(K.shape[1])
                if verbose:
                    print("  mu", mu, "->", K.shape[1], flush=True)
        if keep_kernel:
            res["kernel"] = K
        return res

    def all_blocks(self, mu=0, nodes=True):
        blocks = [self.line_block(c) for c in CELLS]
        if nodes:
            blocks += [self.node_block(g, mu) for g in GRID_LINES]
        return np.concatenate(blocks, axis=0)


PRIMES = (524287, 524269, 524261, 524257, 524243, 524231, 524219, 524221)


def _is_prime(q):
    return q > 1 and all(q % t for t in range(2, int(q ** 0.5) + 1))


def rref_mod(M, p):
    """Reduced row echelon form mod p of a small integer matrix; returns (R, pivot columns)."""
    M = np.array(M, dtype=np.int64) % p
    r, n = M.shape
    piv, row = [], 0
    for col in range(n):
        if row >= r:
            break
        nz = np.flatnonzero(M[row:, col])
        if nz.size == 0:
            continue
        q = row + int(nz[0])
        if q != row:
            M[[row, q]] = M[[q, row]]
        M[row] = (M[row] * pow(int(M[row, col]), -1, p)) % p
        others = np.flatnonzero(M[:, col])
        others = others[others != row]
        if others.size:
            M[others] = (M[others] - np.outer(M[others, col], M[row])) % p
        piv.append(col)
        row += 1
    return M[:row], piv


def ratrec(a, M):
    """Rational reconstruction: n/d = a mod M with |n|, |d| <= sqrt(M/2), or None."""
    from fractions import Fraction
    from math import isqrt
    bound = isqrt(M // 2)
    r0, r1, s0, s1 = M, a % M, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    return Fraction(r1, s1) if s1 > 0 else Fraction(-r1, -s1)


def modular_kernel(m, n, T, p, mu=None, mu_by_line=None, seed=0):
    """Kernel modulo p of the line conditions and the chosen node conditions (N0 x dim)."""
    pr = Problem(m, n, T, p=p, seed=seed)
    K = None
    blocks = [pr.line_block(c) for c in CELLS]
    if mu is not None:
        blocks += [pr.node_block(g, mu) for g in GRID_LINES]
    if mu_by_line:
        blocks += [pr.node_block(g, k) for g, k in mu_by_line.items()]
    for B in blocks:
        if B.shape[0] == 0:
            continue
        B = B.astype(np.float64)
        if K is None:
            K = nullspace_mod(B, p)[0]
        elif K.shape[1]:
            K = matmul_mod(K, nullspace_mod(matmul_mod(B, K, p), p)[0], p)
    if K is None:
        K = np.eye(pr.N0)
    return pr, K


def exact_kernel(m, n, T, mu=None, mu_by_line=None, nprimes=5):
    """Basis over Q of the solution space, reconstructed from the reduced echelon bases modulo
    several primes and checked modulo one further prime.  mu=None: line conditions only (sections
    off the nodes); mu=k: order >= k along all exceptional curves; mu_by_line={grid line: k}:
    conditions at individual triple points.  Returns (Problem, [ {(A, B): Fraction} ]) with
    primitive integer coefficient vectors.  The result is an exact kernel only if the dimension
    modulo the primes equals the dimension over Q; verify the forms independently
    (explicit_forms.py does)."""
    from fractions import Fraction
    from math import gcd
    assert all(_is_prime(q) for q in PRIMES)
    data, pivots, modulus = [], None, 1
    for p in PRIMES[:nprimes]:
        pr, K = modular_kernel(m, n, T, p, mu, mu_by_line)
        Rm, piv = rref_mod(np.rint(K.T).astype(np.int64), p)
        assert pivots is None or pivots == piv, "pivot pattern depends on the prime"
        pivots = piv
        data.append((p, Rm))
    if not pivots:
        return pr, []
    nrow, ncol = data[0][1].shape
    out = []
    # CRT
    acc = [[0] * ncol for _ in range(nrow)]
    for p, Rm in data:
        inv = pow(modulus, -1, p)
        for i in range(nrow):
            row = Rm[i]
            a = acc[i]
            for j in range(ncol):
                a[j] += modulus * (((int(row[j]) - a[j]) * inv) % p)
        modulus *= p
    for i in range(nrow):
        vec = [ratrec(v, modulus) for v in acc[i]]
        assert all(v is not None for v in vec), "rational reconstruction failed: use more primes"
        den = 1
        for v in vec:
            den = den * v.denominator // gcd(den, v.denominator)
        ints = [int(v * den) for v in vec]
        g = 0
        for v in ints:
            g = gcd(g, v)
        ints = [v // g for v in ints]
        out.append({(pr.xs[pr.ia[j]], pr.ws[pr.ib[j]]): ints[j] for j in range(ncol) if ints[j]})
    # check modulo a fresh prime (different sample points)
    pchk = PRIMES[nprimes]
    prc = Problem(m, n, T, p=pchk, seed=7)
    blocks = [prc.line_block(c) for c in CELLS]
    if mu is not None:
        blocks += [prc.node_block(g, mu) for g in GRID_LINES]
    if mu_by_line:
        blocks += [prc.node_block(g, k) for g, k in mu_by_line.items()]
    index = {(prc.xs[prc.ia[j]], prc.ws[prc.ib[j]]): j for j in range(prc.N0)}
    for dct in out:
        v = np.zeros(prc.N0, dtype=np.int64)
        for key, c in dct.items():
            v[index[key]] = c % pchk
        for B in blocks:
            if B.shape[0]:
                assert not np.any((B @ v) % pchk), "reconstructed vector fails modulo the check prime"
    return pr, out


def total_dimension(m, n, mus=(0,), p=P_DEFAULT, verbose=False):
    """Sum over all characters: dimensions of H^0(W - E, S^m Omega(n h)) ('orb') and of
    H^0(W, S^m Omega(n h - mu E)).  Returns (totals, per-orbit table)."""
    tot = {"orb": 0, **{int(mu): 0 for mu in mus}}
    table = []
    for T, size in character_orbits(n % 2):
        r = Problem(m, n, T, p=p).solve(mus=mus)
        tot["orb"] += size * r["orb"]
        for mu in mus:
            tot[int(mu)] += size * r["mu"][int(mu)]
        table.append((T, size, r))
        if verbose and (r["orb"] or any(r["mu"].values())):
            print(len(T), T, "x%d" % size, "N0=%d" % r["N0"], "orb=%d" % r["orb"], r["mu"], flush=True)
    return tot, table
