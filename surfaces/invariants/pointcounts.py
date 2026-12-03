"""Exact point counts over finite fields for the surfaces X_A (k = 7, 8, 9; k = 6 optional).

Checks, for each named configuration and each prime p >= 5 in the list:
 (1) #X_A(F_p) by brute-force enumeration of P^(k-1)(F_p) on the k-3 quadrics,
     against the fibre formula  sum_P (1/2)[prod(1+chi(l_c(P))) + prod(1-chi(l_c(P)))].
 (2) the singular F_p-points of X_A found by the Jacobian criterion on the
     enumerated points, against the predicted F_p-rational nodes above the triple
     points of A.
 (3) the geometric fibre sizes over each stratum (complement, open lines, double
     points, triple points), by brute force over F_(p^2), and e(X~_A) assembled from
     them and the point-count polynomials of the strata evaluated at q = 1.
 (4) trace of Frobenius on H^2 of the resolution, a_p = #X~(F_p) - 1 - p^2,
     against the Weil bound |a_p| <= b2 p.
 (5) for primes p = 1 mod 24: the trace of Frobenius on each chi_I-isotypic piece
     of H^2 with |I| <= 4 equals p * h_I (all of these pieces are spanned by
     curves defined over Q(sqrt(-1), sqrt(2), sqrt(3))).

  python surfaces/invariants/pointcounts.py [--k6]

Running time: about 1-3 minutes (single thread).
"""
import json
import os
import sys
from itertools import combinations

import numpy as np

from arrangement import CELLS, form, det3, relations

HERE = os.path.dirname(os.path.abspath(__file__))


def legendre_table(p):
    t = np.full(p, -1, dtype=np.int64)
    t[0] = 0
    for x in range(1, p):
        t[(x * x) % p] = 1
    return t


def plane_points(p):
    """P^2(F_p) as integer vectors (m, S, D), first nonzero coordinate 1."""
    out = [(1, a, b) for a in range(p) for b in range(p)]
    out += [(0, 1, b) for b in range(p)]
    out.append((0, 0, 1))
    return np.array(out, dtype=np.int64)


def form_values(A, P, p):
    F = np.array([form(c) for c in A], dtype=np.int64)  # k x 3
    return (P @ F.T) % p  # npts x k


def fibre_count(A, p, chi):
    P = plane_points(p)
    V = form_values(A, P, p)
    X = chi[V]
    a = np.prod(1 + X, axis=1)
    b = np.prod(1 - X, axis=1)
    return int(np.sum((a + b) // 2))


def projective_vectors(n, p, lead):
    """All vectors of F_p^n whose first nonzero coordinate is at index `lead` and equals 1."""
    m = n - lead - 1
    tail = np.indices((p,) * m).reshape(m, -1).T if m > 0 else np.zeros((1, 0), dtype=np.int64)
    N = tail.shape[0]
    out = np.zeros((N, n), dtype=np.int64)
    out[:, lead] = 1
    out[:, lead + 1:] = tail
    return out


def rank_mod_p(M, p):
    M = [list(map(int, r)) for r in M]
    rank = 0
    rows, cols = len(M), len(M[0])
    for c in range(cols):
        piv = next((r for r in range(rank, rows) if M[r][c] % p), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][c], p - 2, p)
        M[rank] = [(x * inv) % p for x in M[rank]]
        for r in range(rows):
            if r != rank and M[r][c] % p:
                f = M[r][c]
                M[r] = [(x - f * y) % p for x, y in zip(M[r], M[rank])]
        rank += 1
    return rank


def brute_force(A, p):
    """Enumerate X_A(F_p) in P^(k-1); return (#points, #singular points)."""
    k = len(A)
    R = np.array(relations(A), dtype=np.int64)  # (k-3) x k
    total = 0
    sing = 0
    for lead in range(k):
        vecs = projective_vectors(k, p, lead)
        for start in range(0, vecs.shape[0], 400000):
            chunk = vecs[start:start + 400000]
            sq = (chunk * chunk) % p
            vals = (sq @ R.T) % p
            ok = np.all(vals == 0, axis=1)
            pts = chunk[ok]
            total += pts.shape[0]
            for x in pts:
                J = (R * (2 * x)[None, :]) % p
                if rank_mod_p(J, p) < k - 3:
                    sing += 1
    return total, sing


def triple_points(A):
    out = []
    for a, b, c in combinations(A, 3):
        if det3(form(a), form(b), form(c)) == 0:
            # the common point
            from arrangement import cross, normalize
            out.append((normalize(cross(form(a), form(b))), (a, b, c)))
    return out


def predicted_rational_nodes(A, p, chi):
    n = 0
    for P, trip in triple_points(A):
        vals = [chi[sum(x * y for x, y in zip(form(d), P)) % p] for d in A if d not in trip]
        a = np.prod([1 + v for v in vals])
        b = np.prod([1 - v for v in vals])
        n += (a + b) // 2
    return int(n)


# --------------------------------------------------------------- F_(p^2) fibres
class Fp2:
    """F_p[t]/(t^2 - nu), elements as pairs (a, b) = a + b t."""

    def __init__(self, p):
        self.p = p
        self.nu = next(x for x in range(2, p) if pow(x, (p - 1) // 2, p) == p - 1)
        self.elems = [(a, b) for a in range(p) for b in range(p)]
        self.sq = {}
        for e in self.elems:
            s = self.mul(e, e)
            self.sq[s] = self.sq.get(s, 0) + 1

    def mul(self, x, y):
        p = self.p
        return ((x[0] * y[0] + self.nu * x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)

    def nsqrt(self, a):
        return self.sq.get(a, 0)


def fibre_size_Fp2(A, P, F2):
    """#points over F_(p^2) of the fibre of X_A over the F_p-point P (brute force over lambda)."""
    p = F2.p
    vals = [sum(x * y for x, y in zip(form(c), P)) % p for c in A]
    total = 0
    for lam in F2.elems:
        if lam == (0, 0):
            continue
        prod = 1
        for v in vals:
            prod *= F2.nsqrt(F2.mul(lam, (v, 0)))
            if prod == 0:
                break
        total += prod
    # nonzero vectors x with x_c^2 = lam l_c for some lam, up to scaling by F_(p^2)^*
    if all(v == 0 for v in vals):
        return None
    return total // (p * p - 1)


def strata(A, p):
    """Point counts over F_p of the strata of P^2 and one sample point of each."""
    P = plane_points(p)
    V = form_values(A, P, p)
    z = np.sum(V == 0, axis=1)
    out = {}
    for mult in (0, 1, 2, 3):
        idx = np.nonzero(z == mult)[0]
        out[mult] = (len(idx), tuple(int(x) for x in P[idx[0]]) if len(idx) else None)
    return out


def euler_from_counts(A, primes):
    """e(X_A singular) and e(X~_A) from stratum point-count polynomials (value at q = 1) and
    F_(p^2) fibre sizes."""
    k = len(A)
    counts = {mult: [] for mult in (0, 1, 2, 3)}
    fibres = {mult: set() for mult in (0, 1, 2, 3)}
    for p in primes:
        st = strata(A, p)
        F2 = Fp2(p)
        for mult in (0, 1, 2, 3):
            n, sample = st[mult]
            counts[mult].append(n)
            if sample is not None:
                fibres[mult].add(fibre_size_Fp2(A, sample, F2))
    e_sing = 0
    polys = {}
    for mult in (0, 1, 2, 3):
        # fit a quadratic in p through the first three primes, check the rest
        xs, ys = primes[:3], counts[mult][:3]
        coeffs = np.polyfit(xs, ys, 2)
        coeffs = [round(c) for c in coeffs]
        for x, y in zip(primes, counts[mult]):
            assert coeffs[0] * x * x + coeffs[1] * x + coeffs[2] == y, (mult, x, y, coeffs)
        polys[mult] = coeffs
        assert len(fibres[mult]) == 1, fibres
        d = fibres[mult].pop()
        e_sing += d * sum(coeffs)  # value at q = 1
    nodes = sum(1 for _ in triple_points(A)) * 2 ** (k - 4)
    return e_sing, e_sing + nodes, polys


# --------------------------------------------------------------- eigen-piece traces
def piece_traces(A, p, chi):
    """Tr(Frob_p | H^2_I) for every even nonempty I subset A, via character sums on the
    blow-up of P^2 at the triple points of A."""
    P = plane_points(p)
    V = form_values(A, P, p)
    X = chi[V]  # npts x k
    trip = triple_points(A)

    def canon(v):
        v = [x % p for x in v]
        lead = next(x for x in v if x)
        inv = pow(lead, p - 2, p)
        return tuple((x * inv) % p for x in v)
    trip_pts = {canon(P_) for P_, _ in trip}
    is_trip = np.array([tuple(int(x) for x in row) in trip_pts for row in P])
    assert int(is_trip.sum()) == len(trip)
    idx = {c: i for i, c in enumerate(A)}
    res = {}
    for size in range(2, len(A) + 1, 2):
        for I in combinations(A, size):
            cols = [idx[c] for c in I]
            s = int(np.sum(np.prod(X[:, cols], axis=1)[~is_trip]))
            # exceptional lines over triple points
            for Pt, cells in trip:
                inter = [c for c in I if c in cells]
                if len(inter) % 2 == 1:
                    continue
                const = 1
                for c in I:
                    if c not in cells:
                        const *= sum(x * y for x, y in zip(form(c), Pt))
                # directions at Pt: P(s) = Pt + u (w1 + s w2); pick w1, w2 spanning a complement
                basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
                w1, w2 = next((u, v) for u, v in combinations(basis, 2) if det3(Pt, u, v) != 0)
                for (aa, bb) in [(1, t) for t in range(p)] + [(0, 1)]:
                    val = const
                    for c in inter:
                        val *= aa * sum(x * y for x, y in zip(form(c), w1)) + bb * sum(x * y for x, y in zip(form(c), w2))
                    s += int(chi[val % p])
            res[I] = s
    return res


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    inv = {r["name"]: r for r in json.load(open(os.path.join(HERE, "invariants.json")))}
    with_k6 = "--k6" in sys.argv
    out = {}
    brute_primes = {6: [5, 7, 11], 7: [5, 7, 11], 8: [5, 7], 9: [5]}
    for c in cfg["configurations"]:
        k = c["k"]
        if k == 6 and not with_k6:
            continue
        A = [tuple(x) for x in c["cells"]]
        name = c["name"]
        rec = {"brute_force": [], "weil": [], "euler": None, "pieces": []}
        for p in brute_primes[k]:
            chi = legendre_table(p)
            nf = fibre_count(A, p, chi)
            nb, ns = brute_force(A, p)
            pred = predicted_rational_nodes(A, p, chi)
            assert nf == nb, (name, p, nf, nb)
            assert ns == pred, (name, p, ns, pred)
            rec["brute_force"].append({"p": p, "points": nb, "singular_points": ns})
        for p in [13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]:
            chi = legendre_table(p)
            n = fibre_count(A, p, chi) + p * predicted_rational_nodes(A, p, chi)
            a = n - 1 - p * p
            rec["weil"].append({"p": p, "points_resolution": n, "a_p": a, "a_p_over_p": round(a / p, 3)})
            assert abs(a) <= inv[name]["b2"] * p
        e_sing, e_res, polys = euler_from_counts(A, [5, 7, 11, 13, 17])
        assert e_res == inv[name]["c2"], (name, e_res)
        rec["euler"] = {"e_singular": e_sing, "e_resolution": e_res, "stratum_polynomials": polys}
        # eigen-piece traces at primes = 1 mod 24
        for p in [73, 97]:
            chi = legendre_table(p)
            tr = piece_traces(A, p, chi)
            from invariants import eigen_pieces
            hs = {tuple(x["I"]): x["h"] for x in eigen_pieces(A)["pieces"]}
            bad = [(I, tr[I], hs[I]) for I in tr if len(I) <= 4 and tr[I] != p * hs[I]]
            assert not bad, (name, p, bad[:5])
            t6 = sorted((tr[I] - p * 0) for I in tr if len(I) == 6)
            # total trace check: trivial piece + all pieces = a_p
            n = fibre_count(A, p, chi) + p * predicted_rational_nodes(A, p, chi)
            a = n - 1 - p * p
            assert a == p * (1 + len(triple_points(A))) + sum(tr.values()), (name, p)
            rec["pieces"].append({"p": p, "all_pieces_size_le4_equal_p_times_dim": True,
                                  "size6_traces": t6,
                                  "size8_traces": sorted(tr[I] for I in tr if len(I) == 8)})
        out[name] = rec
        print(name, "brute force", rec["brute_force"], "e(X~) from counts =", e_res,
              "max |a_p|/p =", max(abs(w["a_p_over_p"]) for w in rec["weil"]), "b2 =", inv[name]["b2"],
              "| size-6 traces at p=73:", rec["pieces"][0]["size6_traces"], flush=True)
    json.dump(out, open(os.path.join(HERE, "pointcounts.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
