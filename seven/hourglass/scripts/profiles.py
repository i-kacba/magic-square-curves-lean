"""Ramification profiles for curves of bidegree (1, d) and (d, 1) on the hourglass surface (hourglass track).

Model: X' -> P^1_u1 x P^1_u2 abelian with group G = Z/4 x Z/2 x Z/2, inertia along u1 = b (b in B1) and
u2 = b' (b' in B2) as in setup.py.  A curve of bidegree (1, d) is the graph u2 = f(u1) of a rational function f
of degree d; its lift to X' has components of genus g with
    2g - 2 = |G_D| (-2 + sum over points y of (1 - 1/ord m_y)),
m_y = (local intersection with u1-lines) * gamma_b + (local intersection with u2-lines) * gamma'_b'.
The lift has genus <= 1 iff the weight sum (1 - 1/ord m_y) is <= 2.  This script enumerates every combinatorial
profile (where the four points u1 = b go, their ramification under f, and the ramification of f over B2) that
satisfies Riemann-Hurwitz for f and weight <= 2, for d = 1..4 (d <= 4 is forced, see REPORT.md), in both
orientations.  Pure combinatorics; existence of f with a surviving profile is a separate question.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/profiles.py
"""
from fractions import Fraction as Fr
from itertools import product

gam1 = {'oo': (1, 0, 0), '1': (1, 1, 1), 'w': (3, 1, 0), 'w2': (3, 0, 1)}
gam2 = {'0': (3, 0, 0), '1': (3, 1, 1), 'w': (1, 1, 0), 'w2': (1, 0, 1)}

def add(a, b): return ((a[0] + b[0]) % 4, (a[1] + b[1]) % 2, (a[2] + b[2]) % 2)
def mul(k, a): return ((k * a[0]) % 4, (k * a[1]) % 2, (k * a[2]) % 2)
def order(a):
    for k in (1, 2, 4):
        if mul(k, a) == (0, 0, 0): return k
def wt(m): return 1 - Fr(1, order(m))

def partitions(n, maxpart=None):
    if maxpart is None: maxpart = n
    if n == 0: yield (); return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest

def enumerate_profiles(src, tgt, d):
    """src: inertia of the lines met once (the 4 points of the identity coordinate); tgt: inertia of the lines
    of the degree-d coordinate f."""
    out = []
    S = list(src); T = list(tgt)
    for assign in product(T + [None], repeat=4):          # where each source point goes
        ranges = [range(1, d + 1) if a is not None else (1,) for a in assign]
        for es in product(*ranges):                       # ramification of f at those points (if in T)
            used = {t: sum(e for e, a in zip(es, assign) if a == t) for t in T}
            if any(used[t] > d for t in T):
                continue
            # weights of the four source points
            w0 = Fr(0); ok = True; ram = 0; npts = 0
            for s, a, e in zip(S, assign, es):
                m = src[s] if a is None else add(src[s], mul(e, tgt[a]))
                if m != (0, 0, 0): w0 += wt(m)
                if a is not None:
                    ram += e - 1; npts += 1
            if w0 > 2: continue
            # non-crossing parts of each fibre over T
            rest = [d - used[t] for t in T]
            for parts in product(*[list(partitions(r)) for r in rest]):
                wtot = w0; r2 = ram
                for t, p in zip(T, parts):
                    for e in p:
                        m = mul(e, tgt[t])
                        if m != (0, 0, 0): wtot += wt(m)
                        r2 += e - 1
                if wtot <= 2 and r2 <= 2 * d - 2:
                    out.append((assign, es, parts, wtot))
    return out

for name, src, tgt in (("(1,d): u2 = f(u1)", gam1, gam2), ("(d,1): u1 = f(u2)", gam2, gam1)):
    print(name)
    for d in range(1, 5):
        sols = enumerate_profiles(src, tgt, d)
        # deduplicate by the multiset of data
        uniq = sorted(set((tuple(a), e, p, w) for a, e, p, w in sols), key=str)
        print(f"  d = {d}: {len(uniq)} admissible profiles")
        if d >= 2:
            for x in uniq[:40]:
                print("     ", x)
