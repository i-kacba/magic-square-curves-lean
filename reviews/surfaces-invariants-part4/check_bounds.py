"""Exact endpoint checks for the Miyaoka and Campedelli inequalities."""
from fractions import Fraction as Q


def minimum(s, k, g, c):
    h = g-1
    a = s+3*k-6*h
    b = k-3*h
    if b == 0:
        return min(Q(c), Q(a, 2)+c)
    if a <= 2*b:
        return Q(a, 2)-2*b+c
    return c-Q(2*b*b, a)


def lower(k, g, c):
    h = g-1
    return Q(2*(k-3*h)**2, c)-3*k+6*h


def floor_parity(s, k):
    i = int(s//1)
    return i-((i-k) % 2)


def ceil_parity(s, k):
    return -floor_parity(-s, k)


def negative(c, g, step, last):
    # For even k, the greatest negative integer of the required parity is -2.
    s = floor_parity(-1, last)
    assert s >= 2*g-2-last and minimum(s, last, g, c) >= 0
    assert minimum(floor_parity(-1, last+step), last+step, g, c) < 0
    cutoff = last+step
    # The quadratic lower bound is increasing on the whole excluded tail.
    assert Q(4*(cutoff-3*(g-1)), c)-3 > 0
    if step == 1:
        assert lower(cutoff, g, c) >= 0
    else:
        assert lower(cutoff, g, c) > -2
    assert cutoff > c-5


def main():
    for c, expected in ((224, (331, 335)), (640, (955, 959))):
        for g, k in enumerate(expected):
            negative(c, g, 1, k)
            print(f'c={c}, genus={g}, unrestricted negative endpoint {k}')
    for g, k in enumerate((954, 958)):
        negative(640, g, 2, k)
        print(f'eight cells, genus={g}, even negative endpoint {k}')
    for g, end in enumerate((332, 337)):
        assert lower(end, g, 224) > 0
        assert Q(4*(end-3*(g-1)), 224)-3 > 0
        assert lower(end-1, g, 224) <= 0
        print(f'seven cells, genus={g}, positive tail from {end}')
    expected_g0 = [0, 0, 2, 14, 20, 246, 468, 5978, 29816]
    expected_g1 = [0, 0, 0, 0, 8, 230, 448, 5930, 29716]
    for k, s0, s1 in zip((100, 300, 332, 336, 338, 400, 448, 1000, 2000), expected_g0, expected_g1):
        assert [ceil_parity(max(0, lower(k, g, 224)), k) for g in (0, 1)] == [s0, s1]
    for g, weak, strong in ((0, 289, 37), (1, 336, 42)):
        assert minimum(floor_parity(Q(weak*weak, 16), weak), weak, g, 28) >= 0
        assert lower(weak+1, g, 28) > floor_parity(Q((weak+1)**2, 16), weak+1)
        continuous_tail = weak+2 if g == 0 else weak+1
        assert lower(continuous_tail, g, 28) > Q(continuous_tail**2, 16)
        assert Q(continuous_tail, 56)-Q(3*(g-1), 7)-3 > 0
        assert lower(strong+1, g, 28) > 0 and minimum(floor_parity(0, strong), strong, g, 28) >= 0
        assert Q(strong+1-3*(g-1), 7)-3 > 0
        print(f'Campedelli, genus={g}: Hodge ceiling relaxation {weak}, disjointness bound {strong}')
    assert minimum(-222, 220, 0, 224) == 0 and lower(220, 0, 224) > -222
    for c in (28, 224, 640):
        for k in (0, c-5):
            assert lower(k, 0, c) <= -2-k
    print('smooth rational boundary exception accounted for by Remark A')


if __name__ == '__main__':
    main()
