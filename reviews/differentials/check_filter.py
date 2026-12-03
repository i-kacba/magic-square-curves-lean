"""Recompute the finite parity filter and the Euler characteristics with integers."""

from functools import lru_cache
from heapq import heapify, heappop, heappush
from itertools import permutations


def nonnegative_quadratic(a,b,c):
    if c < 0 or a+b+c < 0:
        return False
    return not (a > 0 and -2*a < b < 0) or 4*a*c >= b*b


def inequalities(d,total,squares):
    a = 4*d*d+18*d
    return (nonnegative_quadratic(a-4*squares,-24*d,54)
            and nonnegative_quadratic(a-3*total,-24*d+6*total,18)
            and nonnegative_quadratic(a-4*squares,-24*d+2*total,34))


@lru_cache(maxsize=None)
def best_vector(total,odd):
    if total < odd or (total-odd)%2:
        return None
    values = [0]*(8-odd)+[1]*odd
    heapify(values)
    for _ in range((total-odd)//2):
        x = heappop(values)
        heappush(values,x+2)
    return tuple(sorted(values))


def s2(t):
    return sum(x*x for x in t)


def witnesses(d,totals):
    A = ((0,1,0),(0,0,1))
    B = ((0,1,1),(0,1,-1))
    O = ((1,1,0),(1,-1,0),(1,0,1),(1,0,-1))
    masks = [[k for k,(m,S,D) in enumerate(A+B+O) if m+i*S+j*D == 0]
             for i in (-1,0,1) for j in (-1,0,1)]
    for total in totals:
        for odd in range(5):
            v = best_vector(total,odd)
            if v is None or not inequalities(d,total,s2(v)):
                continue
            for vec in set(permutations(v)):
                a,b,o = sum(vec[:2]),sum(vec[2:4]),sum(vec[4:])
                if b >= a and a+b+2*o >= d and all(sum(vec[k] for k in L) <= d for L in masks):
                    return vec
    return None


def parity_filter():
    plain = []
    g1 = []
    g0 = []
    for d in range(6,153):
        for total in range(3*d+1):
            q,r = divmod(total,8)
            if not inequalities(d,total,8*q*q+r*(2*q+1)):
                continue
            plain.append((d,total))
            even = best_vector(total,0)
            if not d%2 and even is not None and inequalities(d,total,s2(even)):
                g1.append((d,total))
            if any(v is not None and inequalities(d,total,s2(v))
                   for v in (best_vector(total,j) for j in range(5))):
                g0.append((d,total))
    assert (len(plain),len(g1),len(g0)) == (2147,524,2125)
    print("Multiplicity-pair counts and maximum degrees:",
          [(len(a),max(d for d,_ in a)) for a in (plain,g1,g0)])
    for d in range(6,153):
        profile = witnesses(d,[S for e,S in g0 if d == e])
        assert profile is not None
        if d in (6,7,147,148,149,150,151,152):
            print("Rational-image parity witness to the numerical inequalities:",d,profile)
    print("Rational-image parity profiles pass the joint numerical tests in all 147 degrees")


def euler():
    def chi(m,K,c):
        num = (m+1)*((2*m*m-2*m+1)*K-(2*m*m+4*m-1)*c)
        assert num%12 == 0
        return num//12

    def split(m):
        C = chi(m,256,224)
        trace = 24*(m+1)*(-1)**m
        return C,(C+trace)//2,(C-trace)//2

    assert all(max(split(m)) < 0 for m in range(1,22))
    assert split(22) == (920,736,184)
    print("Euler characteristics at degree 22:", split(22))


if __name__ == "__main__":
    parity_filter()
    euler()
