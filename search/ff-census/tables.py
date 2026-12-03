"""Markdown tables for REPORT.md from census run files and analysis files.

Usage: python tables.py --runs R1.jsonl R2.jsonl ... --analysis A1.jsonl ... [--names 7a ...]
Prints: (1) the census table (configuration x prime: degrees with non-planar non-degenerate classes,
and the multiple covers of conics counted separately), (2) the list of survivors with lift status.
"""
import argparse
import json
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--analysis", nargs="*", default=[])
    a = ap.parse_args()
    runs = {}
    for f in a.runs:
        for line in open(f):
            r = json.loads(line)
            runs[(r["name"], r["p"], r["d"])] = r  # later files override earlier ones
    ana = {}
    for f in a.analysis:
        for line in open(f):
            x = json.loads(line)
            ana[(x["name"], x["p"], x["d"], x["index"])] = x
    names = sorted({k[0] for k in runs})
    primes = sorted({k[1] for k in runs})
    degs = sorted({k[2] for k in runs})
    print("| config | " + " | ".join("p = %d" % p for p in primes) + " |")
    print("|---|" + "---|" * len(primes))
    for n in names:
        row = []
        for p in primes:
            items = []
            maxd = 0
            for d in degs:
                r = runs.get((n, p, d))
                if not r:
                    continue
                if r["status"] != "ok":
                    items.append("d=%d %s" % (d, r["status"]))
                    continue
                maxd = max(maxd, d)
                nd = [c for c in r["classes"] if c["nondeg"]]
                planar = r["summary"].get("planarRaw", 0)
                if nd:
                    tags = []
                    for i, c in enumerate(nd):
                        x = ana.get((n, p, d, i))
                        if x is None:
                            tags.append("?")
                        elif x.get("mu", 1) > 1:
                            tags.append("cover")
                        elif x.get("lifts_to_precision"):
                            tags.append("lifts")
                        else:
                            tags.append("v=%s" % x.get("residual_min_valuation"))
                    items.append("d=%d: %d (%s)" % (d, len(nd), ", ".join(sorted(set(tags)))))
                if planar:
                    items.append("d=%d: %d planar covers" % (d, planar))
            row.append(("; ".join(items) if items else "none") + " [d<=%d]" % maxd)
        print("| %s | %s |" % (n, " | ".join(row)))
    print()
    print("| config | p | d | span rank | tangent dim | lift | residual valuation |")
    print("|---|---|---|---|---|---|---|")
    for k in sorted(ana):
        x = ana[k]
        if x.get("mu", 1) != 1:
            continue
        print("| %s | %d | %d | %s | %s | %s | %s |" % (x["name"], x["p"], x["d"], x["span_rank"],
              x.get("tangent_dim"), "yes" if x.get("lifts_to_precision") else "no",
              ">= %d" % x.get("precision") if x.get("lifts_to_precision") else x.get("residual_min_valuation")))
    print()
    te = theorem_e(runs, ana)
    print("| config | " + " | ".join("p = %d" % p for p in primes) + " | best |")
    print("|---|" + "---|" * (len(primes) + 1))
    for n in names:
        vals = [te[(n, p)] for p in primes]
        best = max(vals)
        print("| %s | %s | %d at p in {%s} |" % (n, " | ".join(str(v) for v in vals), best,
              ", ".join(str(p) for p, v in zip(primes, vals) if v == best)))


def theorem_e(runs, ana):
    """Largest D such that no curve of root degree <= D has a good chart at p (Theorem E):
    the census is empty below the first non-empty degree E, and the classes at E do not lift."""
    out = {}
    names = sorted({k[0] for k in runs})
    primes = sorted({k[1] for k in runs})
    for n in names:
        for p in primes:
            degs = sorted(d for (nn, pp, d) in runs if nn == n and pp == p and runs[(nn, pp, d)]["status"] == "ok")
            D = 0
            for d in degs:
                if d != D + 1:
                    break
                r = runs[(n, p, d)]
                nd = [c for c in r["classes"] if c["nondeg"]]
                if not nd and not r["summary"].get("planarRaw", 0):
                    D = d
                    continue
                lifts = any(ana.get((n, p, d, i), {}).get("lifts_to_precision") or
                            ana.get((n, p, d, i), {}).get("mu", 1) > 1 or (n, p, d, i) not in ana
                            for i in range(len(nd))) or r["summary"].get("planarRaw", 0)
                D = d - 1 if lifts else d
                break
            out[(n, p)] = D
    return out


if __name__ == "__main__":
    main()
