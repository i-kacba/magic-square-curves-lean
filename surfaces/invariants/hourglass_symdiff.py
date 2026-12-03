"""Symmetric differentials on the resolved hourglass surface X~_7f from its product-quotient structure
(PART4.md section 2).

X' = (H1 x H2)/G, G = <e_1, e_w, e_w2, tau> ~ C4 x C2 x C2 (tau^2 = e_1 e_w e_w2), with
  H1: v^2 = u^3 - 1,      h_l^2 = (u - l) v,        l^3 = 1,
  H2: v^2 = u(u^3 - 1),   k_l^2 = u (u - l) v,
e_l changing the sign of h_l and k_l, tau: v -> -v, h_l -> i h_l, k_l -> i k_l on both factors
(exotic/REPORT.md section 2 and its review).  X~_7f is the minimal resolution of X'; its singular points are
16 points 1/4(1,1) (pairs of ramification points with the same label) and 24 nodes.

H^0(X~, S^m Omega) = the G-invariant elements of (+)_{a+b=m} H^0(H1, K^a) (x) H^0(H2, K^b) that extend over
the exceptional curves.  Bases: each H^0(H_i, K^a) splits into 16 characters, the chi-part being
R(u) M_chi du^a with M_chi = v^eps prod h_l^{a_l} and R in an explicit space of rational functions in u.
Extension at a point with local group mu_r acting by scalars on eigen-uniformisers (w1, w2): in torus weight
E = (E1, E2) the binary form F_E = sum_a c_{a,E} xi^a eta^(m-a) (c_{a,E} = coefficient of
w1^(E1-a) w2^(E2-m+a) dw1^a dw2^(m-a)) must be divisible by (xi - eta)^N, N = m - (E1+E2)/r
(local_invariants.py, PART3.md section 1.1); equivalently sum_a a^j c_{a,E} = 0 for j < N.
Everything is computed modulo a prime p = 1 mod 24 in which the needed square roots exist; a kernel
dimension modulo p is an upper bound for the dimension over Q-bar (ranks can only drop modulo p), so a zero
kernel is a proof.

  python surfaces/invariants/hourglass_symdiff.py M_MIN M_MAX [--p P] [--out FILE]
"""
import argparse
import json
import os
import time
from itertools import product

import numpy as np
from flint import nmod_mat, nmod_poly

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------- prime field
def is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def sqrt_mod(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        raise ValueError("non-residue")
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


class Field:
    def __init__(self, p):
        self.p = p
        g = 2
        while True:  # generator of the 24th roots of unity
            z = pow(g, (p - 1) // 24, p)
            if all(pow(z, 24 // q, p) != 1 for q in (2, 3)):
                break
            g += 1
        self.i = pow(z, 6, p)        # primitive 4th root of unity
        self.w = pow(z, 8, p)        # primitive 3rd root of unity
        self.lam = [1, self.w, self.w * self.w % p]


# ---------------------------------------------------------------- Laurent series with relative precision
class Ser:
    """w^v * f(w), f a unit power series known to R terms (R = Ser.R for every series)."""
    R = 0
    P = 0

    def __init__(self, v, poly):
        self.v, self.f = v, poly

    @staticmethod
    def make(v, coeffs):
        """From exact coefficients c_0 + c_1 w + ... (times w^v); strips leading zeros."""
        c = [x % Ser.P for x in coeffs]
        k = 0
        while c[k] == 0:
            k += 1
        return Ser(v + k, nmod_poly(c[k:k + Ser.R], Ser.P))

    def __mul__(self, o):
        return Ser(self.v + o.v, (self.f * o.f).truncate(Ser.R))

    def inv(self):
        return Ser(-self.v, self.f.inverse_series_trunc(Ser.R))

    def __pow__(self, e):
        if e < 0:
            return self.inv() ** (-e)
        return Ser(self.v * e, self.f.pow_trunc(e, Ser.R))

    def sqrt(self):
        assert self.v % 2 == 0
        p = Ser.P
        c0 = int(self.f[0])
        s = nmod_poly([sqrt_mod(c0, p)], p)
        half = pow(2, p - 2, p)
        prec = 1
        while prec < Ser.R:
            prec = min(2 * prec, Ser.R)
            s = ((s + (self.f.truncate(prec) * s.inverse_series_trunc(prec)).truncate(prec)) * half).truncate(prec)
        return Ser(self.v // 2, s)

    def coeffs(self, need):
        """Coefficients of w^0 .. w^(need-1) (the series must have v >= 0 and v + R >= need)."""
        assert self.v >= 0 and self.v + Ser.R >= need
        out = [0] * need
        fc = self.f.coeffs()
        for k, x in enumerate(fc):
            n = self.v + k
            if n >= need:
                break
            out[n] = int(x)
        return out


# ---------------------------------------------------------------- the two curves
CHARS = list(product((0, 1), repeat=4))   # (eps, a1, a2, a3): M = v^eps prod h_l^{a_l}


def orders(curve, label, chi, a):
    """Order of M_chi du^a at a point with the given label (normalised valuation on H_curve)."""
    eps, al = chi[0], chi[1:]
    s = sum(al)
    if curve == 1:
        if label == "inf":
            return -6 * eps - 5 * s - 5 * a
        return 2 * eps + 3 * al[label] + (s - al[label]) + 3 * a
    if label == "zero":
        return 2 * eps + 3 * s + 3 * a
    if label == "inf":                     # unramified over u = oo on H2
        return -2 * eps - 2 * s - 2 * a
    return 2 * eps + 3 * al[label] + (s - al[label]) + 3 * a


def basis_shape(curve, chi, a):
    """Denominator exponents n and dimension of the chi-part of H^0(H_curve, K^a):
    basis u^j / D(u), j = 0 .. dim-1, with D = prod_l (u - l)^{n_l} (times u^{n_zero} on H2)."""
    n = {k: orders(curve, k, chi, a) // 4 for k in range(3)}
    if curve == 1:
        top = sum(n.values()) + orders(curve, "inf", chi, a) // 4
    else:
        n["zero"] = orders(curve, "zero", chi, a) // 4
        top = sum(n.values()) + orders(curve, "inf", chi, a)
    return n, max(0, top + 1)


def h0K(a):
    return 1 if a == 0 else (9 if a == 1 else 8 * (2 * a - 1))


class Point:
    """A branch point with an eigen-uniformiser w: w^4 = u - l (finite l), w^4 = 1/u (oo on H1), w^4 = u (0 on H2)."""

    def __init__(self, F, curve, label):
        self.curve, self.label = curve, label
        p, lam = F.p, F.lam
        if curve == 1 and label == "inf":
            u = Ser.make(-4, [1])
            lin = {k: Ser.make(-4, [1, 0, 0, 0, -lam[k]]) for k in range(3)}      # u - l = w^-4 (1 - l w^4)
            du = Ser.make(-5, [-4])
        elif curve == 2 and label == "zero":
            u = Ser.make(4, [1])
            lin = {k: Ser.make(0, [-lam[k], 0, 0, 0, 1]) for k in range(3)}
            du = Ser.make(3, [4])
        else:
            l0 = lam[label]
            u = Ser.make(0, [l0, 0, 0, 0, 1])
            lin = {k: (Ser.make(4, [1]) if k == label else Ser.make(0, [l0 - lam[k], 0, 0, 0, 1])) for k in range(3)}
            du = Ser.make(3, [4])
        v2 = lin[0] * lin[1] * lin[2]
        if curve == 2:
            v2 = u * v2
        v = v2.sqrt()
        h = []
        for k in range(3):
            h2 = lin[k] * v
            if curve == 2:
                h2 = u * h2
            h.append(h2.sqrt())
        self.u, self.lin, self.du, self.v, self.h = u, lin, du, v, h

    def section_series(self, chi, a, n_den, count, need):
        eps, al = chi[0], chi[1:]
        base = self.du ** a
        if eps:
            base = base * self.v
        for k in range(3):
            if al[k]:
                base = base * self.h[k]
            if n_den[k]:
                base = base * (self.lin[k] ** (-n_den[k]))
        if n_den.get("zero"):
            base = base * (self.u ** (-n_den["zero"]))
        out = []
        cur = base
        for j in range(count):
            out.append(cur.coeffs(need))
            cur = cur * self.u
        return np.array(out, dtype=np.int64).reshape(count, need)


# ---------------------------------------------------------------- group
def gmul(g, h):
    b = tuple((x + y + (g[3] & h[3])) % 2 for x, y in zip(g[:3], h[:3]))
    return b + ((g[3] + h[3]) % 2,)


GROUP = [b + (c,) for b in product((0, 1), repeat=3) for c in (0, 1)]


def char_value(F, chi, g):
    p = F.p
    eps, al = chi[0], chi[1:]
    val = 1
    for k in range(3):
        if al[k] and g[k]:
            val = -val
    if g[3]:
        t = pow(F.i, sum(al), p)
        if eps:
            t = -t
        val = val * t
    return val % p


def gen(label):
    """Stabiliser generator acting by i on the eigen-uniformiser (checked by check_eigen)."""
    if label in ("inf", "zero"):
        return (1, 1, 1, 1)                 # tau^-1 = tau e_1 e_w e_w2
    return tuple(1 if k == label else 0 for k in range(3)) + (1,)   # e_l tau


def subgroup(gens):
    S = {(0, 0, 0, 0)}
    frontier = list(S)
    while frontier:
        x = frontier.pop()
        for g in gens:
            y = gmul(x, g)
            if y not in S:
                S.add(y)
                frontier.append(y)
    return S


def coset_reps(S):
    reps, seen = [], set()
    for g in GROUP:
        if g in seen:
            continue
        reps.append(g)
        for s in S:
            seen.add(gmul(g, s))
    return reps


def check_eigen(F, label, chi, a, S):
    """The generator acting by i on w multiplies the section by chi(gen): every exponent n with a non-zero
    coefficient satisfies i^(n + a) = chi(gen)."""
    target = char_value(F, chi, gen(label))
    nz = np.nonzero(S.any(axis=0))[0]
    return all(pow(F.i, int(n) + a, F.p) == target for n in nz)


# ---------------------------------------------------------------- assembly
LAB1 = [0, 1, 2, "inf"]
LAB2 = [0, 1, 2, "zero"]


def dual(chi):
    return ((chi[0] + sum(chi[1:])) % 2,) + chi[1:]


class System:
    def __init__(self, F, m):
        self.F, self.m, p = F, m, F.p
        self.need = 3 * m + 1
        Ser.P, Ser.R = p, self.need + 8
        shapes = {}
        for curve in (1, 2):
            for a in range(m + 1):
                tot = 0
                for chi in CHARS:
                    shapes[curve, chi, a] = basis_shape(curve, chi, a)
                    tot += shapes[curve, chi, a][1]
                assert tot == h0K(a), (curve, a, tot, h0K(a))
        self.blocks = []                    # (a, chi, chi2, offset, c1, c2)
        off = 0
        for a in range(m + 1):
            for chi in CHARS:
                c1 = shapes[1, chi, a][1]
                c2 = shapes[2, dual(chi), m - a][1]
                if c1 and c2:
                    self.blocks.append((a, chi, dual(chi), off, c1, c2))
                    off += c1 * c2
        self.ncol = off
        self.ser = {}
        for curve, labs in ((1, LAB1), (2, LAB2)):
            for L in labs:
                pt = Point(F, curve, L)
                for a in range(m + 1):
                    for chi in CHARS:
                        n, cnt = shapes[curve, chi, a]
                        if cnt:
                            S = pt.section_series(chi, a, n, cnt, self.need)
                            assert check_eigen(F, L, chi, a, S), (curve, L, chi, a)
                            self.ser[curve, L, chi, a] = S
        self.points = []
        for L1 in LAB1:
            for L2 in LAB2:
                quarter = (L1 == L2) or (L1 == "inf" and L2 == "zero")
                for g in coset_reps(subgroup([gen(L1), gen(L2)])):
                    self.points.append(("1/4(1,1)" if quarter else "A1", L1, L2, g))
        assert sum(x[0] == "1/4(1,1)" for x in self.points) == 16 and sum(x[0] == "A1" for x in self.points) == 24

    def rows(self, point):
        typ, L1, L2, g = point
        F, m, p = self.F, self.m, self.F.p
        r = 4 if typ == "1/4(1,1)" else 2
        out = []
        for S in range(0, r * m, r):
            N = m - S // r
            for E1 in range(S + 1):
                E2 = S - E1
                alo, ahi = max(0, m - E2), min(m, E1)
                if ahi < alo:
                    continue
                k = min(N, ahi - alo + 1)
                vecs = {}
                for a, chi, chi2, off, c1, c2 in self.blocks:
                    if a < alo or a > ahi:
                        continue
                    x1 = self.ser[1, L1, chi, a][:, E1 - a]
                    if not x1.any():
                        continue
                    x2 = self.ser[2, L2, chi2, m - a][:, E2 - (m - a)]
                    if not x2.any():
                        continue
                    blk = (np.outer(x1, x2) % p) * char_value(F, chi2, g) % p
                    vecs.setdefault(a, []).append((off, blk.ravel()))
                if not vecs:
                    continue
                for j in range(k):
                    row = np.zeros(self.ncol, dtype=np.int64)
                    for a, lst in vecs.items():
                        aj = pow(a, j, p)
                        for off, vec in lst:
                            row[off:off + len(vec)] = (row[off:off + len(vec)] + aj * vec) % p
                    out.append(row)
        return np.array(out, dtype=np.int64).reshape(len(out), self.ncol)

    def rank(self, mats):
        A = np.vstack(mats)
        M = nmod_mat(A.shape[0], A.shape[1], A.ravel().tolist(), self.F.p)
        return M.rank()

    def kernel_dim(self, pts, label, verbose=True):
        """Kernel of the conditions at the given points, adding points until the kernel is 0."""
        stack, nrows = [], 0
        kd = self.ncol
        next_check = self.ncol + 64
        for idx, pt in enumerate(pts):
            R = self.rows(pt)
            stack.append(R)
            nrows += R.shape[0]
            last = idx == len(pts) - 1
            if nrows >= next_check or last:
                next_check = int(1.3 * nrows)
                kd = self.ncol - self.rank(stack)
                if verbose:
                    print("    %-8s after %2d points (%6d rows): kernel %d" % (label, idx + 1, nrows, kd), flush=True)
                if kd == 0:
                    return 0, idx + 1
                if nrows > 3 * self.ncol and not last:   # keep memory bounded: compress to a row basis
                    A = np.vstack(stack)
                    M = nmod_mat(A.shape[0], A.shape[1], A.ravel().tolist(), self.F.p)
                    Rr, rk = M.rref()
                    E = np.array([[int(x) for x in row] for row in Rr.tolist()[:rk]], dtype=np.int64)
                    stack, nrows = [E.reshape(rk, self.ncol)], rk
        return kd, len(pts)


def lattice_count(r, m):
    """Local obstruction dimension at 1/r(1,1): sum over weights of min(N, n_E) (= hbar0(r, 1, m))."""
    tot = 0
    for S in range(0, r * m, r):
        N = m - S // r
        for E1 in range(S + 1):
            nE = min(m, E1) - max(0, m - (S - E1)) + 1
            if nE > 0:
                tot += min(N, nE)
    return tot


def run(F, m, local_checks=2, verbose=True, quarter_only=False):
    t0 = time.time()
    sysm = System(F, m)
    quarter = [x for x in sysm.points if x[0] == "1/4(1,1)"]
    nodes = [x for x in sysm.points if x[0] == "A1"]
    res = {"m": m, "p": F.p, "invariant_dim": sysm.ncol}
    if verbose:
        print("m=%d: %d G-invariant product forms" % (m, sysm.ncol), flush=True)
    # local surjectivity checks: rank at one point versus the local obstruction dimension
    loc = []
    for pt in quarter[:local_checks] + nodes[:local_checks]:
        R = sysm.rows(pt)
        r = 4 if pt[0] == "1/4(1,1)" else 2
        loc.append({"type": pt[0], "labels": [str(pt[1]), str(pt[2])], "g": list(pt[3]), "rows": int(R.shape[0]),
                    "rank": sysm.rank([R]) if R.shape[0] else 0, "local_obstruction": lattice_count(r, m)})
        if verbose:
            print("    local %-8s rows %5d rank %5d local obstruction %5d" % (
                pt[0], loc[-1]["rows"], loc[-1]["rank"], loc[-1]["local_obstruction"]), flush=True)
    res["local"] = loc
    if quarter_only:      # large m: the node stage needs the full stack in memory; skip it
        res["kernel_nodes_only"], res["nodes_used"] = -1, 0
    else:
        res["kernel_nodes_only"], res["nodes_used"] = sysm.kernel_dim(nodes, "nodes", verbose)
    res["kernel_quarter_only"], res["quarter_used"] = sysm.kernel_dim(quarter, "quarter", verbose)
    if res["kernel_quarter_only"] == 0 or res["kernel_nodes_only"] == 0:
        res["h0_upper"] = 0
    elif quarter_only:
        res["h0_upper"] = res["kernel_quarter_only"]
    else:
        res["h0_upper"], _ = sysm.kernel_dim(quarter + nodes, "all", verbose)
    res["seconds"] = round(time.time() - t0, 1)
    return res


def pick_prime(start):
    p = start - start % 24 + 1
    while True:
        p += 24
        if not is_prime(p):
            continue
        try:
            F = Field(p)
            Ser.P, Ser.R = p, 16
            for L in LAB1:
                Point(F, 1, L)
            for L in LAB2:
                Point(F, 2, L)
            return p
        except ValueError:
            continue


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mmin", type=int)
    ap.add_argument("mmax", type=int)
    ap.add_argument("--p", type=int, default=0)
    ap.add_argument("--out", default=os.path.join(HERE, "hourglass_symdiff.json"))
    ap.add_argument("--quarter-only", action="store_true")
    args = ap.parse_args()
    p = args.p or pick_prime(1 << 30)
    F = Field(p)
    data = json.load(open(args.out)) if os.path.exists(args.out) else {}
    for m in range(args.mmin, args.mmax + 1):
        res = run(F, m, quarter_only=args.quarter_only)
        data["%d@%d" % (m, p)] = res
        print("m=%d p=%d: invariant %d, kernel nodes-only %d, quarter-only %d, h0(S^m Omega) <= %d  (%.1f s)" % (
            m, p, res["invariant_dim"], res["kernel_nodes_only"], res["kernel_quarter_only"], res["h0_upper"],
            res["seconds"]), flush=True)
        json.dump(data, open(args.out, "w"), indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
