"""Check that pattern-mode anchors (census --anchors pattern) give exactly the same classes as the
breadth-first orbit search over all forms, for every configuration in the given (p, d) ranges.

Usage: python compare_modes.py --bin census --p 17 --d 1 2 3 4 5 6 [--cache DIR]
Prints one line per (configuration, p, d) and a final verdict; exit code 1 on any difference.
"""
import argparse
import subprocess
import sys

from run_census import cell_string, load_configs


def classes(cmd):
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return sorted(l.split(" ", 4)[4] for l in out.splitlines() if l.startswith("CLASS"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--p", type=int, nargs="+", required=True)
    ap.add_argument("--d", type=int, nargs="+", required=True)
    ap.add_argument("--k", type=int, nargs="+", default=[7, 8, 9])
    ap.add_argument("--cache", default=None)
    ap.add_argument("--configs", default=None)
    a = ap.parse_args()
    bad = 0
    for p in a.p:
        for d in a.d:
            for c in load_configs(a.k, a.configs):
                cs = cell_string(c["cells"])
                base = [a.bin, str(p), str(d), cs, "--quiet", "--skip-planar"]
                bfs = classes(base + (["--cache", a.cache] if a.cache else []))
                pat = classes(base + ["--anchors", "pattern"])
                same = bfs == pat
                bad += not same
                print("%s p=%d d=%d bfs=%d pattern=%d %s" % (c["name"], p, d, len(bfs), len(pat), "same" if same else "DIFFERENT"), flush=True)
    print("VERDICT", "all same" if not bad else "%d differences" % bad)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
