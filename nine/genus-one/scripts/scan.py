"""Dimension tables for symmetric differentials on the nine-square surface (mod p).

usage:  sage-python scan.py M N [PRIME] [--trivial] [--orbits A:B]

For degree M and twist N (sections of S^M Omega(N*h - mu*E)) and every D4-orbit of
characters T with |T| = N mod 2, prints and stores

    orb        dim of sections over V minus the nodes (line conditions only)
    mu = -floor(M/2) .. 1   dim of sections with order >= mu along every exceptional curve
               (mu = 0: regular on the resolution; mu < 0: pole of order <= -mu allowed)

Output: ../data/scan_m{M}_n{N}_p{PRIME}.json (one record per orbit, appended as they finish).
Dimensions are computed modulo PRIME: they are upper bounds for the dimension over Q, and
a zero is a proof of zero.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from symdiff import Problem, character_orbits  # noqa: E402
from modlin import P_DEFAULT  # noqa: E402


def main():
    argv = sys.argv[1:]
    lo, hi = 0, 10 ** 9
    if "--orbits" in argv:
        k = argv.index("--orbits")
        lo, hi = map(int, argv[k + 1].split(":"))
        del argv[k:k + 2]
    trivial = "--trivial" in argv
    args = [a for a in argv if a != "--trivial"]
    m, n = int(args[0]), int(args[1])
    p = int(args[2]) if len(args) > 2 else P_DEFAULT
    mus = list(range(-(m // 2), 2))
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data",
                       "scan_m%d_n%d_p%d.json" % (m, n, p))
    done = {}
    if os.path.exists(out):
        with open(out) as fh:
            done = {tuple(map(tuple, r["T"])): r for r in json.load(fh)}
    orbits = character_orbits(n % 2)
    if trivial:
        orbits = [o for o in orbits if len(o[0]) == 0]
    t00 = time.time()
    for idx, (T, size) in enumerate(orbits):
        if not (lo <= idx < hi) or T in done:
            continue
        t0 = time.time()
        r = Problem(m, n, T, p=p).solve(mus=mus)
        r["orbit_size"] = size
        r["orbit_index"] = idx
        r["mu"] = {str(k): v for k, v in r["mu"].items()}
        r["seconds"] = round(time.time() - t0, 1)
        done[T] = r
        print(idx, "|T|=%d" % len(T), list(T), "x%d" % size, "N0=%d" % r["N0"], "orb=%d" % r["orb"],
              "mu:", r["mu"], "%.0fs" % r["seconds"], flush=True)
        with open(out, "w") as fh:
            json.dump(sorted(done.values(), key=lambda r: r["orbit_index"]), fh, indent=0)
    tot_orb = sum(r["orbit_size"] * r["orb"] for r in done.values())
    tot = {mu: sum(r["orbit_size"] * r["mu"][str(mu)] for r in done.values()) for mu in mus}
    print("m=%d n=%d p=%d orbits=%d/%d  total orb=%d  totals by mu=%s  (%.0fs)"
          % (m, n, p, len(done), len(orbits), tot_orb, tot, time.time() - t00))


if __name__ == "__main__":
    main()
