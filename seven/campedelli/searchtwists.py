"""Task 3: search rational points on every locally soluble twist X_A^d (twists.json).

For each configuration A and each locally soluble twist d, three cells a, b, c of A (the first
non-collinear triple in the order of A) are set to d_a x^2, d_b y^2, d_c z^2 with 1 <= x, y, z <= N; the
compiled twistsearch.c tests the other four cells.  Every hit is re-verified here with exact integer
arithmetic (independently of the C code), reduced to a primitive (m : S : D), and classified as
non-degenerate (nine distinct non-zero entries) or not.
Usage (repository root):  .venv/bin/python seven/campedelli/searchtwists.py BINARY N
  BINARY = path of the compiled twistsearch.c (cc -O2 -o BINARY twistsearch.c -lm).
Output: search_N<N>.json
"""
import itertools
import json
import math
import os
import subprocess
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campedelli import CELLS, form, det3, load_configurations  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def adjugate(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    return [[e * i - f * h, c * h - b * i, b * f - c * e],
            [f * g - d * i, a * i - c * g, c * d - a * f],
            [d * h - e * g, b * g - a * h, a * e - b * d]]


def is_sq(n):
    return n >= 0 and math.isqrt(n) ** 2 == n


def run(binary, N):
    confs = load_configurations(7)
    tw = json.load(open(os.path.join(HERE, "twists.json")))
    out = {}
    for name in sorted(confs):
        A = [tuple(c) for c in tw[name]["A"]]
        triple = next(t for t in itertools.combinations(range(7), 3)
                      if det3(*(form(A[i]) for i in t)) != 0)
        M = [list(form(A[i])) for i in triple]
        det = det3(*M)
        adj = adjugate(M)
        others = [i for i in range(7) if i not in triple]
        res = []
        for row in tw[name]["rows"]:
            if not row["soluble"]:
                continue
            d = row["d"]
            args = [str(N), str(det)]
            for e in others:
                fe = form(A[e])
                ce = [sum(fe[r] * adj[r][k] for r in range(3)) for k in range(3)]
                ke = [ce[k] * d[triple[k]] for k in range(3)]
                args += [str(x) for x in ke] + [str(det * d[e])]
                assert max(abs(x) for x in ke) * 3 * N * N * abs(det * d[e]) < 2**62
            p = subprocess.run([binary] + args, capture_output=True, text=True, check=True)
            sols = []
            for line in p.stdout.split():
                pass
            nums = [int(x) for x in p.stdout.split()]
            pts = set()
            for x, y, z in zip(nums[0::3], nums[1::3], nums[2::3]):
                w = [d[triple[0]] * x * x, d[triple[1]] * y * y, d[triple[2]] * z * z]
                P = [sum(adj[r][k] * w[k] for k in range(3)) for r in range(3)]
                g = math.gcd(math.gcd(P[0], P[1]), P[2])
                P = [v // g for v in P]
                if P[0] < 0 or (P[0] == 0 and P[1] < 0):
                    P = [-v for v in P]
                vals = [P[0] + c[0] * P[1] + c[1] * P[2] for c in A]
                # exact check: all l_c / d_c lie in one square class, i.e. l_c * d_c * l_a * d_a squares
                ok = all(v != 0 for v in vals) and all(is_sq(vals[i] * d[i] * vals[0] * d[0]) for i in range(7))
                assert ok, (name, d, P)
                pts.add(tuple(P))
            pts = sorted(pts, key=lambda P: max(abs(v) for v in P))
            info = []
            for P in pts:
                allv = [P[0] + i * P[1] + j * P[2] for (i, j) in CELLS]
                info.append({"mSD": P, "nondegenerate": 0 not in allv and len(set(allv)) == 9})
            nnd = sum(1 for x in info if x["nondegenerate"])
            res.append({"d": d, "h": row["h"], "points": info[:50], "n_points": len(info), "n_nondegenerate": nnd})
            print(f"{name} d={d} points={len(info)} non-degenerate={nnd}"
                  + (f" first: {next(x['mSD'] for x in info if x['nondegenerate'])}" if nnd else ""), flush=True)
        out[name] = {"A": A, "triple": [A[i] for i in triple], "N": N, "twists": res}
    with open(os.path.join(HERE, f"search_N{N}.json"), "w") as f:
        json.dump(out, f, indent=0)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
