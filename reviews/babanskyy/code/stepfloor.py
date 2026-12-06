"""Least possible step of a board after combining: (i) the step carries three distinct
progressions of squares (rows or columns of m+iS+jD); (ii) Babanskyy R1: some prime >= 23
divides it; (iii) aiXiv:2612.02222 and Heard: E_{sf(step)} has rank >= 2 (one step rank >= 3), read from the
heights census (classes <= 20000; larger classes reported as 'unknown').
Exact integers.  Usage: python3 -I stepfloor.py census-20000.csv [LIM]"""
import sys, csv
from math import gcd, isqrt

LIM = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
rank = {}
with open(sys.argv[1]) as f:
    for row in csv.DictReader(f):
        rank[int(row['n'])] = (int(row['rank_lower']), int(row['rank_upper']))


def factor(n):
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


cnt = {}
m = 2
while (m - 1) * m * (m + 1) * 4 <= LIM:
    for k in range(1, m):
        if (m + k) % 2 == 0 or gcd(m, k) != 1:
            continue
        A = m * k * (m - k) * (m + k)
        if 4 * A > LIM:
            continue
        g = 1
        while 4 * A * g * g <= LIM:
            d = 4 * A * g * g
            cnt[d] = cnt.get(d, 0) + 1
            g += 1
    m += 1

three = sorted(d for d, c in cnt.items() if c >= 3)
print("differences <= %d carrying >= 3 progressions: %d; least: %s" % (LIM, len(three), three[:6]))
rows = []
for d in three:
    f = factor(d)
    sf = 1
    for p, e in f.items():
        if e % 2:
            sf *= p
    big = max(f) >= 23
    rk = rank.get(sf)
    rows.append((d, f, sf, big, rk))
ok2 = [r for r in rows if r[3] and r[4] is not None and r[4][0] >= 2]
ok3 = [r for r in rows if r[3] and r[4] is not None and r[4][0] >= 3]
unk = [r for r in rows if r[3] and r[4] is None]
print("least d with >=3 progressions and a prime >= 23:", [(r[0], r[1], r[2], r[4]) for r in rows if r[3]][:4])
print("... and class of rank >= 2 (certified):", [(r[0], r[1], r[2], r[4]) for r in ok2][:4])
print("... and class of rank >= 3 (certified):", [(r[0], r[1], r[2], r[4]) for r in ok3][:4])
print("least with class > 20000 (rank not in census):", [(r[0], r[1], r[2]) for r in unk][:3])
# for comparison: drop R1 (prime >= 23) to see what it adds
ok2n = [r for r in rows if r[4] is not None and r[4][0] >= 2]
ok3n = [r for r in rows if r[4] is not None and r[4][0] >= 3]
print("without R1: least rank>=2:", [(r[0], r[1], r[2]) for r in ok2n][:3], " least rank>=3:", [(r[0], r[1], r[2]) for r in ok3n][:3])
