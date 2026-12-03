"""Frobenius on the anti-invariant cohomology of the six-line double planes.

For a six-cell set T let Y_T: y^2 = f_T = prod_{c in T} l_c, and Ytilde_T its
minimal resolution (a K3 surface).  For a prime p >= 5 (good reduction: the
incidences of the nine lines are the same mod p) and q = p^k,

    tr(Frob_q | H^2(Ytilde_T)^-) = a_q(T) := sum_{P in P^2(F_q)} chi_q(f_T(P)),

(REPORT.md, Lemma K1): the invariant part is spanned by the pull-back of a line
and the exceptional curves, all defined over F_p, so its trace is q*(16+n3).
d = dim H^2(Ytilde_T)^- = 6 - n3(T).

F_q is represented by integers 0..q-1 (base-p digit vectors of polynomials
modulo a fixed irreducible polynomial); chi_q(x) = (-1)^{log_g x} from a
discrete-log table.  Exact integer arithmetic; numpy only for vectorisation.

Usage:  python frobenius.py P K   -> traces a_{p^k}(T), k = 1..K, for the 16
labels, appended to frobenius_traces.json (keyed by p, k).
"""
import json
import os
import sys

import numpy as np

from grid import CELLS, HERE, ROMAN, bremner_label

OUT = os.path.join(HERE, 'frobenius_traces.json')


def six_sets():
    """One six-cell set per Bremner label (first in lexicographic order)."""
    from itertools import combinations
    reps = {}
    for comb in combinations(range(9), 6):
        lab = bremner_label(set(comb))
        reps.setdefault(lab, comb)
    return {lab: reps[lab] for lab in ROMAN}


def find_irreducible(p, k):
    """Monic irreducible polynomial of degree k over F_p with a primitive root x."""
    import itertools
    if k == 1:
        # primitive root of F_p
        for g in range(2, p):
            if all(pow(g, (p - 1) // r, p) != 1 for r in prime_factors(p - 1)):
                return None, g
    q = p ** k
    for coeffs in itertools.product(range(p), repeat=k):
        poly = list(coeffs)          # x^k + c_{k-1} x^{k-1} + ... + c_0, coeffs = (c_0..c_{k-1})
        if poly[0] == 0:
            continue
        # x must have order q-1 in F_p[x]/(poly)
        ok = True
        for r in prime_factors(q - 1):
            if polypow_is_one(poly, (q - 1) // r, p, k):
                ok = False
                break
        if ok and polypow_is_one(poly, q - 1, p, k):
            return poly, None
    raise RuntimeError


def prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def mulmod(a, b, poly, p, k):
    prod = [0] * (2 * k - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                prod[i + j] = (prod[i + j] + x * y) % p
    for d in range(2 * k - 2, k - 1, -1):
        c = prod[d]
        if c:
            prod[d] = 0
            for i in range(k):
                prod[d - k + i] = (prod[d - k + i] - c * poly[i]) % p
    return prod[:k]


def polypow_is_one(poly, e, p, k):
    result = [1] + [0] * (k - 1)
    base = [0, 1] + [0] * (k - 2)
    while e:
        if e & 1:
            result = mulmod(result, base, poly, p, k)
        base = mulmod(base, base, poly, p, k)
        e >>= 1
    return result == [1] + [0] * (k - 1)


def field_tables(p, k):
    """Return (q, logparity, add) where elements are ints 0..q-1 (digits = coefficients),
    logparity[x] = log_g(x) mod 2 for x != 0 (and -1 for x = 0)."""
    q = p ** k
    par = np.full(q, -1, dtype=np.int8)
    if k == 1:
        _, g = find_irreducible(p, 1)
        x = 1
        for e in range(q - 1):
            par[x] = e & 1
            x = x * g % p
        return q, par
    poly, _ = find_irreducible(p, k)
    # iterate powers of x, vectorised over the digit representation
    cur = [1] + [0] * (k - 1)
    pw = [p ** i for i in range(k)]
    for e in range(q - 1):
        idx = sum(c * w for c, w in zip(cur, pw))
        par[idx] = e & 1
        # multiply by x
        top = cur[-1]
        cur = [0] + cur[:-1]
        if top:
            cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    assert (par[1:] >= 0).all()
    return q, par


def digits(x, p, k):
    return [(x // p ** i) % p for i in range(k)]


def add_vec(a, b, p, k):
    """Digit-wise addition of int-encoded F_q elements (numpy arrays)."""
    out = np.zeros_like(a)
    pw = 1
    for _ in range(k):
        out += ((a // pw % p + b // pw % p) % p) * pw
        pw *= p
    return out


def neg_vec(a, p, k):
    out = np.zeros_like(a)
    pw = 1
    for _ in range(k):
        out += ((-(a // pw % p)) % p) * pw
        pw *= p
    return out


def traces(p, k, sets):
    q, par = field_tables(p, k)
    elems = np.arange(q, dtype=np.int64)
    negs = neg_vec(elems, p, k)
    res = {lab: 0 for lab in sets}

    def chi_prod(values):
        """values: list of arrays of field elements (the six l_c); returns sum of chi(prod)."""
        zero = np.zeros(values[0].shape, dtype=bool)
        s = np.zeros(values[0].shape, dtype=np.int64)
        for v in values:
            zero |= (v == 0)
            s += par[v]
        return int(np.sum(np.where(zero, 0, 1 - 2 * (s & 1))))

    # chart m = 1: points (1, S, D), S, D in F_q; loop over S, vectorise over D
    one = 1
    for S in range(q):
        Svec = np.full(q, S, dtype=np.int64)
        D = elems
        lin = {}
        for c, (i, j) in enumerate(CELLS):
            v = np.full(q, one, dtype=np.int64)
            if i == 1:
                v = add_vec(v, Svec, p, k)
            elif i == -1:
                v = add_vec(v, np.full(q, negs[S]), p, k)
            if j == 1:
                v = add_vec(v, D, p, k)
            elif j == -1:
                v = add_vec(v, negs, p, k)
            lin[c] = v
        for lab, T in sets.items():
            res[lab] += chi_prod([lin[c] for c in T])
    # line at infinity m = 0: points (0, 1, D) and (0, 0, 1)
    D = elems
    lin = {}
    for c, (i, j) in enumerate(CELLS):
        v = np.zeros(q, dtype=np.int64)
        if i == 1:
            v = add_vec(v, np.full(q, 1), p, k)
        elif i == -1:
            v = add_vec(v, np.full(q, negs[1]), p, k)
        if j == 1:
            v = add_vec(v, D, p, k)
        elif j == -1:
            v = add_vec(v, negs, p, k)
        lin[c] = v
    for lab, T in sets.items():
        res[lab] += chi_prod([lin[c] for c in T])
    for lab, T in sets.items():
        # point (0, 0, 1): l_c = j, an F_p element, encoded as the constant digit j mod p
        vals = [np.array([CELLS[c][1] % p]) for c in T]
        res[lab] += chi_prod(vals)
    return res


def main():
    p = int(sys.argv[1])
    K = int(sys.argv[2])
    sets = six_sets()
    data = {}
    if os.path.exists(OUT):
        with open(OUT) as fh:
            data = json.load(fh)
    for k in range(1, K + 1):
        key = f"{p}^{k}"
        if key in data:
            continue
        r = traces(p, k, sets)
        data[key] = r
        print(key, r, flush=True)
        with open(OUT, 'w') as fh:
            json.dump(data, fh, indent=1, sort_keys=True)


if __name__ == '__main__':
    main()
