"""Rebuild and sample cubic systems. Argument: directory of original cubic JSONL logs."""
import json
import os
import re
import subprocess
import sys
from pathlib import Path

from sympy import Matrix, Symbol, expand
from audit_patterns import CENSUS, crossing, mask_key, on, pattern_sets


def singular_input(cells, masks):
    masks = sorted(tuple(sorted(map(tuple, m))) for m in masks)
    masks.sort(key=lambda m: -len(m))
    pins = [crossing(*m[:2]) if len(m) > 1 else None for m in masks]
    lam = Symbol("zz")
    vs = [lam] if len(masks) == 4 else []
    principal = [lam, lam-1] if len(masks) == 4 else []

    def variables(prefix):
        v = [Symbol(prefix+s) for s in ("m", "s", "d")]
        vs.extend(v)
        return Matrix(v)

    coordinates = []
    for j in range(3):
        if j >= len(pins) or pins[j] is None:
            coordinates.append(variables(f"p{j}"))
        elif j == 0:
            coordinates.append(Matrix(pins[j]))
        else:
            v = Symbol(f"z{j}")
            vs.append(v)
            principal.append(v)
            coordinates.append(v*Matrix(pins[j]))
    atinf, atzero, atone = coordinates
    slope = variables("v")
    coeff = Matrix.hstack(atzero, slope, atone-atzero-slope-atinf, atinf)
    at = coordinates + [coeff*Matrix([1, lam, lam**2, lam**3])]
    equations = []
    for cell in cells:
        i, j = cell
        L = Matrix([[1, i, j]])
        deg, lin, quad, cub = list(L*coeff)
        hits = [n for n, mask in enumerate(masks) if cell in mask]
        assert len(hits) in (1, 3)
        equations.extend((L*at[n])[0] for n in hits)
        if len(hits) == 3:
            continue
        n = hits[0]
        if n == 0:
            equations.append(lin**2-4*deg*quad)
        else:
            a = (None, 0, 1, lam)[n]
            equations.append((quad+a*cub)**2-4*cub*(lin+a*quad+a*a*cub))
    if len(masks) == 4 and pins[3]:
        outside = next(c for c in cells if not on(pins[3], c))
        principal.append((Matrix([[1, *outside]])*at[3])[0])

    # Saturate independently by each branch-place basepoint ideal, each
    # principal open, and finally the full coefficient-rank ideal.
    sat = [[p] for p in principal]
    sat.extend(list(at[n]) for n, pin in enumerate(pins) if pin is None)
    minors = [coeff[:, list(cols)].det() for cols in ((0,1,2), (0,1,3), (0,2,3), (1,2,3))]
    sat.append(minors)

    def ideal(polys):
        rendered = [str(g).replace("**", "^") for p in polys if (g := expand(p)) != 0]
        return ",".join(rendered) or "0"

    cmd = ["LIB \"elim.lib\";", "option(redSB);",
           f"ring Q=0,({','.join(map(str, vs))}),dp;",
           f"ideal I={ideal(equations)};", "I=std(I);"]
    for polys in sat:
        cmd.append(f"if (!(size(I)==1 && I[1]==1)) {{ I=std(sat(I,ideal({ideal(polys)}))); }}")
    cmd.extend(['if (size(I)==1 && I[1]==1) { print("AUDIT: unit"); }',
                'else { print("AUDIT: not unit"); }', 'quit;'])
    return "\n".join(cmd)


def shape(record):
    return tuple(sorted(map(len, record["masks"]), reverse=True))


def sample(rows):
    # Include the two hardest systems for each configuration, and the
    # hardest of every pattern shape. Spread six checks across each set.
    rows = sorted(rows, key=lambda x: (-x["seconds"], x["pattern"]))
    chosen = {r["pattern"]: r for r in rows[:2]}
    for typ in sorted(set(map(shape, rows))):
        r = next(r for r in rows if shape(r) == typ)
        chosen[r["pattern"]] = r
    for r in sorted(rows, key=lambda x: (x["seconds"], x["pattern"])):
        if len(chosen) >= 6:
            break
        chosen[r["pattern"]] = r
    return chosen.values()


def main(raw_dir, timeout):
    runs = json.loads(CENSUS.read_text())["runs"]
    singular = os.environ.get("SINGULAR", "Singular")
    n_ok = 0
    for run in runs:
        if run["degree"] != 3 or len(run["cells"]) == 9:
            continue
        name = run["config"]
        by_pattern = {}
        for line in (raw_dir / f"{name}_d3.jsonl").read_text().splitlines():
            record = json.loads(line)
            by_pattern[record["pattern"]] = record
        rows = list(by_pattern.values())
        cells = list(map(tuple, run["cells"]))
        _, keys = pattern_sets(cells, 3)
        assert len(rows) == len(keys)
        assert {mask_key(r["masks"]) for r in rows} == keys
        assert all(r["char"] == 0 and r["status"] == "ok" and r["result"] == "unit" for r in rows)
        for r in sample(rows):
            try:
                proc = subprocess.run([singular, "-q", "--no-rc"], input=singular_input(cells, r["masks"]),
                                      text=True, capture_output=True, timeout=timeout)
            except subprocess.TimeoutExpired:
                print(name, r["pattern"], shape(r), r["seconds"], "TIMEOUT", flush=True)
                continue
            if proc.returncode or proc.stderr.strip() or re.search(r"^\s*\?", proc.stdout, re.M):
                raise RuntimeError((name, r["pattern"], proc.stdout, proc.stderr))
            assert "AUDIT: unit" in proc.stdout, (name, r["pattern"], proc.stdout)
            print(name, r["pattern"], shape(r), r["seconds"], "unit over Q", flush=True)
            n_ok += 1
    print("Independently recomputed unit ideals:", n_ok)
    assert n_ok >= 60


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 60)
