"""Which (d, S1) survive the three Miyaoka inequalities of the degree bound (REPORT.md, section 5).

d  = degree of the plane image of a curve of geometric genus 1 on the resolved nine-square surface,
S1 = sum of its multiplicities at the eight triple points, S2 = sum of their squares.

    F_W  = 27/4 - 3 a d              + a^2 (d^2/2 + 9d/4 - S2/2)
    F_Z  =  9/4 - 3 a d + (3/4) a S1 + a^2 (d^2/2 + 9d/4 - (3/8) S1)
    F_Z' = 17/4 - 3 a d + (1/4) a S1 + a^2 (d^2/2 + 9d/4 - S2/2)

must all be >= 0 for every a in [0, 1].  F_W and F_Z' decrease in S2, so the least admissible
S2 is the worst case.  Two versions of "least S2":

    real     S2 = S1^2/8                       (as in the literature; S1 integer)
    integer  S2 = least sum of 8 squares of non-negative integers with sum S1, subject to
             the Bezout conditions (sum of the multiplicities on each cell line <= d)

Exact rational arithmetic; runs in a few seconds.  This re-derives independently the table
D(0..12) and the bound d <= 152, and prints the shape of the surviving region.
"""
from fractions import Fraction as Fr


def qmin(A, B, C):
    """min of A a^2 + B a + C over a in [0, 1]."""
    best = min(C, A + B + C)
    if A > 0:
        v = -B / (2 * A)
        if 0 < v < 1:
            best = min(best, C - B * B / (4 * A))
    return best


def survives(d, S1, S2):
    base = Fr(d * d, 2) + Fr(9 * d, 4)
    fw = qmin(base - Fr(S2, 2), -3 * d, Fr(27, 4))
    fz = qmin(base - Fr(3 * S1, 8), -3 * d + Fr(3 * S1, 4), Fr(9, 4))
    fzp = qmin(base - Fr(S2, 2), -3 * d + Fr(S1, 4), Fr(17, 4))
    return fw >= 0 and fz >= 0 and fzp >= 0


def s2_integer(S1):
    q, r = divmod(S1, 8)
    return q * q * (8 - r) + (q + 1) * (q + 1) * r


if __name__ == "__main__":
    DMAX = 170
    real, integ = {}, {}
    for d in range(1, DMAX + 1):
        for S1 in range(0, 3 * d + 1):
            if survives(d, S1, Fr(S1 * S1, 8)):
                real.setdefault(d, []).append(S1)
            # equidistribution over the 8 triple points satisfies Bezout on every cell line iff
            # ceil-parts fit: at most 4 points on a line, so 4*ceil(S1/8) <= d suffices; otherwise
            # the true minimum of S2 is larger still, and using s2_integer stays a valid lower bound.
            if survives(d, S1, s2_integer(S1)):
                integ.setdefault(d, []).append(S1)
    dmax_real, dmax_int = max(real), max(integ)
    print("largest surviving d: real S2 = S1^2/8: %d;  integer S2: %d" % (dmax_real, dmax_int))
    assert dmax_real == 152
    D = [max(d for d in real if S1 in real[d]) for S1 in range(13)]
    print("D(0..12) =", D)
    assert D == [4, 5, 6, 7, 7, 8, 9, 10, 11, 12, 12, 13, 14]
    print("\nshape of the surviving region (real S2):  d : S1 range, sigma = S1/d range, #survivors")
    for d in list(range(1, 13)) + [16, 20, 30, 40, 60, 80, 100, 120, 140, 150, 151, 152]:
        s = real.get(d, [])
        if s:
            print("  %3d : S1 in [%3d, %3d]   sigma in [%.3f, %.3f]   %d values"
                  % (d, min(s), max(s), min(s) / d, max(s) / d, len(s)))
    tot = sum(len(v) for v in real.values())
    tot6 = sum(len(v) for d, v in real.items() if d >= 6)
    print("\nnumber of surviving pairs (d, S1): %d in all, %d with d >= 6" % (tot, tot6))
    smin = min(min(v) / d for d, v in real.items() if d >= 6)
    smax = max(max(v) / d for d, v in real.items() if d >= 6)
    print("for d >= 6 every survivor has %.4f <= S1/d <= %.4f" % (smin, smax))
    for thr in (Fr(1, 5), Fr(1, 3), Fr(1, 2), Fr(2, 3), Fr(3, 4), 1, Fr(6, 5), Fr(3, 2), 2, 3):
        left = sorted(d for d, v in real.items() if d >= 6 and any(Fr(S1, d) >= thr for S1 in v))
        print("  a section with j/p > %-4s (zero on curves with S1/d < j/p) leaves %3d degrees d >= 6%s"
              % (thr, len(left), (", from %d to %d" % (left[0], left[-1])) if left else ""))
