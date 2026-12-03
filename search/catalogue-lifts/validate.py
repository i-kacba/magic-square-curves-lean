"""Validation of lifts_core against the published numbers of the earlier attack.

  nine cells: J0, J1 -> genus 9 (32 components, k = 3, b = 4)          [their C5]
  nine cells: relation curves 012, 021, 102 -> genus 89 (k = 5, b = 15) [their PART5 sec. 4]
  nine cells: zero-cell lines m+-S+-D -> 5, m+-S, m+-D -> 17, m = 0 -> 1 [their C2]
  nine cells: S = 0, D = 0 -> genus 0, 64 components                    [their C2]
  seven / eight cells: least genus over the 36 / 9 sets for 012, 021, 102 -> 7 / 29
                                                    [REPO prior/heights/REPORT.md 4.3 item 4]
Run from the repository root:
  sage-python -u search/catalogue-lifts/validate.py
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lifts_core import Curve, lift_record, CELLS, R3, cell_sets  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
cat = {c['id']: c for c in json.load(open(os.path.join(ROOT, 'prior/heights/curves.json')))['curves']}

NINE = tuple(CELLS)
checks = []


def check(label, got, want):
    ok = got == want
    checks.append(ok)
    print('%-58s got %-14s want %-14s %s' % (label, got, want, 'OK' if ok else 'FAIL'), flush=True)


t0 = time.time()
for name in ('J0', 'J1'):
    C = Curve(R3(cat[name]['equation']), name)
    r = lift_record(C, NINE)
    check('%s nine cells (g_B, k, b, genus, components)' % name,
          (r['g_B'], r['k'], r['b'], r['genus'], r['components']), (1, 3, 4, 9, 32))

for name in ('line-cell-1-1', 'line-cell+1+1', 'line-cell-1+1', 'line-cell+1-1'):
    C = Curve(R3(cat[name]['equation']), name)
    check('%s nine cells genus' % name, lift_record(C, NINE)['genus'], 5)
for name in ('line-cell-1+0', 'line-cell+1+0', 'line-cell+0-1', 'line-cell+0+1'):
    C = Curve(R3(cat[name]['equation']), name)
    check('%s nine cells genus' % name, lift_record(C, NINE)['genus'], 17)
C = Curve(R3(cat['line-m0']['equation']), 'm0')
r = lift_record(C, NINE)
check('m = 0 nine cells (genus, components, field)', (r['genus'], r['components'], r['field']),
      (1, 16, 'Q(sqrt(-1))'))
for name in ('line-S0', 'line-D0'):
    C = Curve(R3(cat[name]['equation']), name)
    r = lift_record(C, NINE)
    check('%s nine cells (genus, components)' % name, (r['genus'], r['components']), (0, 64))

sets = cell_sets()
for name in ('profile-012', 'profile-021', 'profile-102'):
    C = Curve(R3(cat[name]['equation']), name)
    r = lift_record(C, NINE)
    check('%s nine cells (g_B, k, b, genus)' % name, (r['g_B'], r['k'], r['b'], r['genus']),
          (0, 5, 15, 89))
    best = {}
    for A in sets:
        if len(A) in (7, 8):
            g = lift_record(C, A)['genus']
            best[len(A)] = min(best.get(len(A), 10 ** 9), g)
    check('%s least genus on seven / eight cells' % name, (best[7], best[8]), (7, 29))

print('all checks passed' if all(checks) else 'SOME CHECKS FAILED', '(%.1f s)' % (time.time() - t0))
