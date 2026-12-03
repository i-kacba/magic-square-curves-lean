"""Irregularity of the double covers of X_A branched exactly at the nodes over an even set S
of triple points (PART2.md section 4).

For a triple point p = {a, b, c} of A (b the middle cell, l_a - 2 l_b + l_c = 0) choose one
of its cells c_p; on X_A the relation x_a^2 + x_c^2 = 2 x_b^2 factors, and
    W_p = {x_{c_p} = 0, (linear factor) = 0} cap X_A
is half of the ramification curve over l_{c_p}, with 2 W_p = div of a linear form.
D = (|S|/2) H - sum_{p in S} W_p is a 2-torsion Weil divisor class, independent of the
choices, and the cover is Z = Spec(O_X + O_X(D)).  Riemann-Roch for Weil divisors on a
surface with A1 points (D non-Cartier exactly at the n_b = 2^(k-4)|S| nodes over S) and
Serre duality give
    q(Z) = h^0(X, I_W(d)) - (chi(O_X) - n_b/4),   d = (k - 6) + |S|/2,
    p_g(Z) = p_g(X) + h^0(X, I_W(d)),
where W = union of the W_p (choices with distinct c_p, so no common components).
h^0(I_W(d)) = dim (R/I_X)_d - dim (R/I_W)_d is computed by Singular over F_P with
P = 1 mod 8 (so sqrt(-1), sqrt(2) exist).  By upper semicontinuity of cohomology the
characteristic-0 irregularity is at most the value mod P; in particular q = 0 mod P gives
q = 0.

  SINGULAR=/path/to/Singular python surfaces/invariants/node_covers.py [name | name:rep ...]
("name": every even set S of triple points; "name:rep": one S of each even size)
"""
import json
import os
import subprocess
import sys
import tempfile
from itertools import combinations
from math import comb

from arrangement import CELLS, form, det3, relations

HERE = os.path.dirname(os.path.abspath(__file__))
P = 10009  # prime, = 1 mod 8


def sqrt_mod(a, p):
    for x in range(p):
        if (x * x - a) % p == 0:
            return x
    raise ValueError


def triples(A):
    out = []
    for t in combinations(A, 3):
        if det3(*(form(c) for c in t)) == 0:
            a, b, c = sorted(t)
            # middle cell: the one with l_a + l_c = 2 l_b
            for mid in t:
                ends = [x for x in t if x != mid]
                if all(form(ends[0])[i] + form(ends[1])[i] == 2 * form(mid)[i] for i in range(3)):
                    out.append((ends[0], mid, ends[1]))
    return out


def sdr(S):
    """Choose distinct cells c_p in p for p in S (backtracking)."""
    choice = {}

    def rec(i, used):
        if i == len(S):
            return True
        for c in S[i]:
            if c not in used:
                choice[i] = c
                if rec(i + 1, used | {c}):
                    return True
        return False
    if not rec(0, frozenset()):
        return None
    return [choice[i] for i in range(len(S))]


def singular_script(A, S, d):
    k = len(A)
    idx = {c: n + 1 for n, c in enumerate(A)}
    R = relations(A)
    quad = ["+".join("(%d)*x(%d)^2" % (r[n], n + 1) for n in range(k) if r[n]) for r in R]
    I = sqrt_mod(P - 1, P)
    s2 = sqrt_mod(2, P)
    cells = sdr(S)
    parts = []
    for (a, b, c), cp in zip(S, cells):
        if cp == b:      # x_b = 0, x_a = i x_c
            parts.append("x(%d), x(%d) - (%d)*x(%d)" % (idx[b], idx[a], I, idx[c]))
        else:            # x_cp = 0, other end = sqrt2 * x_b
            other = a if cp == c else c
            parts.append("x(%d), x(%d) - (%d)*x(%d)" % (idx[cp], idx[other], s2, idx[b]))
    lines = ['LIB "primdec.lib";', 'LIB "elim.lib";', "option(redSB);",
             "ring R = %d, (x(1..%d)), dp;" % (P, k),
             "ideal IX = " + ", ".join(quad) + ";", "ideal IXs = std(IX);",
             "ideal IW = 1;"]
    for n, pt in enumerate(parts):
        lines += ["ideal J%d = IX, %s;" % (n, pt),
                  "def SJ%d = sat(J%d, maxideal(1));" % (n, n),
                  'if (typeof(SJ%d) == "list") { J%d = SJ%d[1]; } else { J%d = SJ%d; }' % (n, n, n, n, n),
                  "J%d = radical(J%d);" % (n, n),
                  'print("degW " + string(%d) + " " + string(mult(std(J%d))) + " dim " + string(dim(std(J%d))));' % (n, n, n),
                  "IW = intersect(IW, J%d);" % n]
    lines += ["IW = std(IW);",
              "int dX = size(kbase(IXs, %d));" % d,
              "int dW = size(kbase(IW, %d));" % d,
              'print("RESULT " + string(dX) + " " + string(dW));', "quit;"]
    return "\n".join(lines)


def run(A, S, singular):
    k = len(A)
    d = (k - 6) + len(S) // 2
    script = singular_script(A, S, d)
    with tempfile.NamedTemporaryFile("w", suffix=".sing", delete=False) as f:
        f.write(script)
        path = f.name
    try:
        for attempt in (1, 2):  # one retry: a transient empty run was seen once
            proc = subprocess.run([singular, "-q", path], capture_output=True, text=True, timeout=3000)
            out = proc.stdout
            if any(l.startswith("RESULT") for l in out.splitlines()):
                break
    finally:
        os.unlink(path)
    res = [l for l in out.splitlines() if l.startswith("RESULT")]
    degs = [l for l in out.splitlines() if l.startswith("degW")]
    if not res:
        raise RuntimeError("Singular exit %s\n%s\n%s" % (proc.returncode, out[-1500:], proc.stderr[-500:]))
    dX, dW = map(int, res[0].split()[1:])
    return d, dX - dW, degs


def main():
    singular = os.environ.get("SINGULAR", "Singular")
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    inv = {r["name"]: r for r in json.load(open(os.path.join(HERE, "invariants.json")))}
    # argument "name" = every even set S of triple points; "name:rep" = one S of each even size
    args = sys.argv[1:] or [c["name"] for c in cfg["configurations"] if c["k"] >= 7]
    mode = {a.split(":")[0]: (a.split(":")[1] if ":" in a else "all") for a in args}
    names = list(mode)
    out = {}
    path = os.path.join(HERE, "node_covers.json")
    if os.path.exists(path):
        out = json.load(open(path))
    for c in cfg["configurations"]:
        if c["name"] not in names:
            continue
        A = [tuple(x) for x in c["cells"]]
        k = len(A)
        T = triples(A)
        assert len(T) == c["t3"]
        chi, pg = inv[c["name"]]["chi"], inv[c["name"]]["pg"]
        rows = []
        for size in range(2, len(T) + 1, 2):
            subsets = list(combinations(T, size))
            if mode[c["name"]] == "rep":
                subsets = subsets[:1]
            for S in subsets:
                d, h0, degs = run(A, list(S), singular)
                nb = 2 ** (k - 4) * size
                q = h0 - (chi - nb // 4)
                rows.append({"S": [[list(x) for x in t] for t in S], "branch_nodes": nb, "d": d,
                             "h0_IW_d": h0, "q": q, "pg_Z": pg + h0, "chi_Z": 2 * chi - nb // 4,
                             "K2_Z": 2 * inv[c["name"]]["K2"], "c2_Zres": 2 * inv[c["name"]]["c2"] - 3 * nb})
                print(c["name"], "|S|=%d nodes=%d d=%d h0=%d q(Z)=%d  W degrees: %s" % (
                    size, nb, d, h0, q, ";".join(x.split(" ", 1)[1] for x in degs)), flush=True)
        out[c["name"]] = rows
        json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
