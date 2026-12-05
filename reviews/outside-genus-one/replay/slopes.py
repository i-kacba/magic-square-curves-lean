"""Replay of Theorem G1E: good integer slopes c of the pencil y = c (x - 2) + 5 through O = (2, 5).

Good: not parallel to a special line (c not 0, 1, -1); the 12 affine special points distinct (the line avoids every
intersection point of two affine special lines); the centre denominators of Lemma D non-zero (c != 2; 8/3 is not an
integer).  Ordered by |c|, negative first."""
from fractions import Fraction as Fr
from itertools import combinations

# affine special lines as (a, b, k): a x + b y = k
LINES = [(1, 0, 0), (1, 0, 1), (1, 0, -1), (0, 1, 0), (0, 1, 1), (0, 1, -1), (1, 1, 0), (1, 1, 2), (1, 1, -2),
         (1, -1, 0), (1, -1, -2), (1, -1, 2)]   # x=k, y=k, x+y=k, x=y, x-y=-2 (y=x+2), x-y=2 (y=x-2)


def bad_slopes():
    bad = {Fr(0), Fr(1), Fr(-1), Fr(2)}
    for (a1, b1, k1), (a2, b2, k2) in combinations(LINES, 2):
        det = a1 * b2 - a2 * b1
        if det == 0:
            continue
        x = Fr(k1 * b2 - k2 * b1, det)
        y = Fr(a1 * k2 - a2 * k1, det)
        if x != 2:
            bad.add((y - 5) / (x - 2))
    return bad


def good_slopes(n):
    bad = bad_slopes()
    out = []
    m = 1
    while len(out) < n:
        for c in (-m, m):
            if Fr(c) not in bad:
                out.append(c)
        m += 1
    return out[:n]


if __name__ == '__main__':
    import sys
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    print(good_slopes(n))
    print('integer bad slopes:', sorted(int(s) for s in bad_slopes() if s.denominator == 1))
