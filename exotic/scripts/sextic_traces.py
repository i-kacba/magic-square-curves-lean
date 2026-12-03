"""Exact character sums of the double sextics y^2 = prod_{c in T} l_c(m,S,D) (exotic track).

For a configuration of seven square cells, H^2 of the seven-square surface splits under the covering group
into pieces indexed by even subsets of the seven cells; only the six-element subsets T carry transcendental
cohomology, namely that of the K3 double plane Y_T: y^2 = prod_{c in T} l_c.  For each prime p this script
computes exactly
    A_T(p) = sum over P in P^2(F_p) of chi(prod_{c in T} l_c(P))     (chi = Legendre symbol, chi(0) = 0),
so that #Y_T(F_p) = p^2 + p + 1 + A_T(p).  If the transcendental lattice of the resolved Y_T has rank 2 with
complex multiplication by Q(sqrt(-d)) then for every odd p of good reduction that is inert in Q(sqrt(-d)),
A_T(p) is p times an integer (the trace of Frobenius on the algebraic part).  The script reports A_T(p)/p for
inert primes of Q(sqrt(-3)) and of Q(i).

Run:  REPO/.venv/bin/python exotic/scripts/sextic_traces.py [config] [pmax]
config: 'hourglass' (released (1,-1),(-1,1)) or 'bremner' (released (-1,0),(-1,1)).
"""
import sys
from sympy import primerange

GRID = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
RELEASED = {"hourglass": [(1, -1), (-1, 1)], "bremner": [(-1, 0), (-1, 1)]}


def traces(cells, p):
    chi = [0] * p
    for a in range(1, p):
        chi[a * a % p] = 1
    for a in range(1, p):
        if chi[a] == 0:
            chi[a] = -1
    pts = [(1, s, d) for s in range(p) for d in range(p)] + [(0, 1, d) for d in range(p)] + [(0, 0, 1)]
    vals = []
    for (m, S, D) in pts:
        vals.append([(m + i * S + j * D) % p for (i, j) in cells])
    out = {}
    for k, c in enumerate(cells):
        tot = 0
        for v in vals:
            prod = 1
            for kk, x in enumerate(v):
                if kk != k:
                    prod = prod * x % p
            tot += chi[prod]
        out[c] = tot  # T = cells minus c
    return out


def main():
    config = sys.argv[1] if len(sys.argv) > 1 else "hourglass"
    pmax = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    cells = [c for c in GRID if c not in RELEASED[config]]
    print("configuration", config, "square cells", cells)
    print("columns: omitted cell c (Y_T with T = cells - {c})")
    for p in primerange(5, pmax):
        t = traces(cells, p)
        tags = []
        if p % 3 == 2:
            tags.append("inert in Q(sqrt-3)")
        if p % 4 == 3:
            tags.append("inert in Q(i)")
        row = "  ".join(f"{t[c]:>6}" + ("*" if t[c] % p == 0 else " ") for c in cells)
        print(f"p={p:>4}  {row}   {'; '.join(tags)}")
    print("'*' marks A_T(p) divisible by p")


if __name__ == "__main__":
    main()
