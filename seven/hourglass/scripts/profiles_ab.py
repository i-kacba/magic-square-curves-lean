"""Ramification profiles for curves of bidegree (a, b), both >= 2, on 7f and 7a (hourglass track, PART2.md §1).
For each (a, b) with 2 <= a, b <= 4 and normalisation genus 0 or 1: enumerate the profiles of orbifold.profiles
(fibre sums, Riemann-Hurwitz over the branch values, weight <= 2 - 2 g(C), delta bound), split by weight, then apply
the exact linear sieve of sieve.py; with a time limit per case.  Writes counts and the surviving profiles (with a
basis of their linear solution space) to data/profiles_ab_<surface>.json after every case.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/profiles_ab.py 7f|7a [seconds per case]
"""
import json, signal, sys, time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from orbifold import CONFIGS, profiles
from sieve import sieve

NAME = sys.argv[1]
LIMIT = int(sys.argv[2]) if len(sys.argv) > 2 else 300
class Timeout(Exception): pass
def alarm(*_): raise Timeout()
signal.signal(signal.SIGALRM, alarm)

for nm in ('7f', '7a'):
    CONFIGS[nm + 'swap'] = {'B1': CONFIGS[nm]['B2'], 'B2': CONFIGS[nm]['B1'], 'inf2': None}

out = {}
for nm in (NAME,):
    for a in (2, 3, 4):
        for b in (2, 3, 4):
            # (a, b) with a > b is (b, a) for the swapped configuration
            cfg, aa, bb = (nm, a, b) if a <= b else (nm + 'swap', b, a)
            for g in (0, 1):
                key = f"{nm} ({a},{b}) genus {g}"
                t = time.time(); signal.alarm(LIMIT)
                try:
                    res = profiles(cfg, aa, bb, genus=g, delta=True)
                    signal.alarm(0)
                except Timeout:
                    print(f"{key}: not finished in {LIMIT} s", flush=True); out[key] = None
                    json.dump(out, open(f'seven/hourglass/data/profiles_ab_{NAME}.json', 'w'), indent=0); continue
                byw = {}
                for r in res: byw[str(r[2])] = byw.get(str(r[2]), 0) + 1
                surv = []
                for r in res:
                    sv = sieve(aa, bb, g, r[0])
                    if sv is not None:
                        surv.append(dict(points=list(map(list, r[0])), extra=list(map(list, r[1])), weight=str(r[2]), **sv))
                dims = {}
                for x in surv: dims[x['dim']] = dims.get(x['dim'], 0) + 1
                print(f"{key}: {len(res)} profiles  by weight {byw}; linear sieve leaves {len(surv)}, by solution "
                      f"dimension {dims}  ({time.time() - t:.0f} s)", flush=True)
                out[key] = dict(count=len(res), by_weight=byw, survivors=surv)
                json.dump(out, open(f'seven/hourglass/data/profiles_ab_{NAME}.json', 'w'), indent=0)
