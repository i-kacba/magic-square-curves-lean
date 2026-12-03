"""Run the finite-field census (census.cpp) over named configurations, primes and root degrees.

Usage:
  python run_census.py --bin PATH/TO/census --out results.jsonl --k 7 8 9 --p 5 7 11 13 --d 1 2 [--all] [--timeout 1800]

Configurations and their names come from surfaces/invariants/configurations.json (orbit
representatives under the eight board symmetries). Each record is keyed by the explicit cell list.
One JSON object per (configuration, p, d) is appended to the output file.
"""
import argparse
import json
import os
import subprocess
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CONFIGS = os.path.join(HERE, "..", "..", "surfaces", "invariants", "configurations.json")


def cell_string(cells):
    s = ["0"] * 9
    for i, j in cells:
        s[(i + 1) * 3 + (j + 1)] = "1"
    return "".join(s)


def load_configs(ks, path=None):
    data = json.load(open(path or CONFIGS))
    return [c for c in data["configurations"] if c["k"] in ks]


def parse(out):
    classes, summary = [], None
    for line in out.splitlines():
        if line.startswith("CLASS"):
            f = line.split()
            rec = {"nondeg": f[4] == "nondeg"}
            for part in f[5:]:
                key, val = part.split("=")
                vals = [int(v) for v in val.split(",")]
                rec[key] = vals if key in ("m", "S", "D") else vals[0]
            classes.append(rec)
        elif line.startswith("SUMMARY"):
            summary = {kv.split("=")[0]: kv.split("=")[1] for kv in line.split()[1:]}
            for k in list(summary):
                if k not in ("A",):
                    try:
                        summary[k] = int(summary[k])
                    except ValueError:
                        pass
    return classes, summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--k", type=int, nargs="+", default=[7, 8, 9])
    ap.add_argument("--p", type=int, nargs="+", default=[5, 7, 11, 13])
    ap.add_argument("--d", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--names", nargs="*", default=None)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--timeout", type=int, default=1800)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--skip-planar", action="store_true")
    ap.add_argument("--configs", default=None, help="configurations.json (default: the repository copy)")
    a = ap.parse_args()
    for d in a.d:
        for p in a.p:
            for c in load_configs(a.k, a.configs):
                if a.names and c["name"] not in a.names:
                    continue
                cs = cell_string(c["cells"])
                cmd = ["nice", "-n", "19", a.bin, str(p), str(d), cs, "--quiet"] + (["--cache", a.cache] if a.cache else []) + (["--skip-planar"] if a.skip_planar else []) + (["--all"] if a.all else [])
                t0 = time.time()
                try:
                    r = subprocess.run(cmd, capture_output=True, text=True, timeout=a.timeout,
                                       env=dict(os.environ, OMP_NUM_THREADS="1"))
                    classes, summary = parse(r.stdout)
                    status = "ok" if r.returncode == 0 and summary else "error rc=%d %s" % (r.returncode, r.stderr[-300:])
                except subprocess.TimeoutExpired:
                    classes, summary, status = [], None, "timeout"
                rec = {"name": c["name"], "cells": c["cells"], "cellstring": cs, "p": p, "d": d,
                       "mode": "all" if a.all else "nondeg", "status": status,
                       "seconds": round(time.time() - t0, 2), "summary": summary, "classes": classes}
                with open(a.out, "a") as fh:
                    fh.write(json.dumps(rec) + "\n")
                nd = sum(1 for x in classes if x["nondeg"])
                print("%s p=%d d=%d %s %.1fs classes=%d nondeg=%d" % (c["name"], p, d, status, rec["seconds"], len(classes), nd), flush=True)


if __name__ == "__main__":
    main()
