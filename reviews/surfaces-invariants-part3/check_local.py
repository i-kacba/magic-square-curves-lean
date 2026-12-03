"""Recompute the finite contraction scans using exact integration by vertical slices."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from time import monotonic


@lru_cache(maxsize=None)
def determinant(chain):
    a,b = 0,1
    for w in chain:
        a,b = b,w*b-a
    return b


def rays(chain):
    r = determinant(chain)
    return [(Q(determinant(chain[:i]),r),Q(determinant(chain[i+1:]),r))
            for i in range(len(chain))]


def eval_line(line,x):
    return line[0]+line[1]*x


def integral_strip(form,low,high,x):
    a,b,c = form
    l,h = eval_line(low,x),eval_line(high,x)
    return (h-l)*(a+b*x+c*(h+l)/2)


@lru_cache(maxsize=None)
def obstruction(chain):
    """Integrate the ray-deficit formula, with no polygon clipping."""
    vs = rays(chain)
    x_end = max(1/x for x,_ in vs)
    y_end = max(1/y for _,y in vs)
    zero = Q(0),Q(0)
    cap = y_end,Q(0)
    cuts = [zero,cap,(Q(1),Q(0)),(Q(1),Q(-1))]
    cuts += [(1/y,-x/y) for x,y in vs]
    cuts = list(set(cuts))
    xs = {Q(0),Q(1),x_end}
    for (a,b),(c,d) in combinations(cuts,2):
        if b != d:
            x = (c-a)/(b-d)
            if 0 < x < x_end:
                xs.add(x)
    xs = sorted(xs)
    accum = Q(0)
    for left,right in zip(xs,xs[1:]):
        xm = (left+right)/2
        vertical = sorted((line for line in cuts if 0 <= eval_line(line,xm) <= y_end),
                          key=lambda line:eval_line(line,xm))
        for bottom,top in zip(vertical,vertical[1:]):
            ym = (eval_line(bottom,xm)+eval_line(top,xm))/2
            W = Q(1-int(xm<1)-int(ym<1)),Q(int(xm<1)),Q(int(ym<1))
            if W[0]+W[1]*xm+W[2]*ym <= 0:
                continue
            active = [(p,q) for p,q in vs if p*xm+q*ym < 1]
            if not active:
                continue
            B = Q(len(active)),-sum(p for p,_ in active),-sum(q for _,q in active)
            a,b,c = (w-z for w,z in zip(W,B))
            xcuts = {left,right}
            for y0,y1 in (bottom,top):
                if b+c*y1:
                    pivot = -(a+c*y0)/(b+c*y1)
                    if left < pivot < right:
                        xcuts.add(pivot)
            xcuts = sorted(xcuts)
            for x0,x1 in zip(xcuts,xcuts[1:]):
                t = (x0+x1)/2
                if a+b*t+c*eval_line(bottom,t) >= 0:
                    pieces = [(B,bottom,top)]
                elif a+b*t+c*eval_line(top,t) <= 0:
                    pieces = [(W,bottom,top)]
                else:
                    divider = -a/c,-b/c
                    pieces = [(W,bottom,divider),(B,divider,top)]
                # Each vertical integral here is a polynomial of degree at most two in x.
                for form,lo,hi in pieces:
                    accum += (x1-x0)*(integral_strip(form,lo,hi,x0)
                                     +4*integral_strip(form,lo,hi,t)
                                     +integral_strip(form,lo,hi,x1))/6
    return accum/determinant(chain)


def chern(chain):
    c2 = len(chain)+1-Q(1,determinant(chain))
    k = sum((x+y-1)*(b-2) for (x,y),b in zip(rays(chain),chain))
    return c2,k


def scalar_checks():
    for r in range(2,7):
        ext = Q((r-1)**2,2*r)-Q(r-2,3)-Q(4,3*(r+1)**2)
        assert obstruction((r,)) == ext
        c2,k = chern((r,))
        h1 = (c2-k)/6-ext
        assert h1 == Q(4,3*(r+1)**2)
        print("scalar", r, "extension", ext, "h1", h1)
    assert obstruction((2,2)) == Q(29,216)
    assert obstruction((2,2,2)) == Q(809,5400)
    A5 = (2,)*5
    c2,k = chern(A5)
    assert (c2-k)/6-obstruction(A5) == Q(106819,132300)
    assert 24*Q(4,27)+16*Q(4,75) == Q(992,225)
    assert 24*Q(4,27)+16*Q(4,75) < Q(32,3)
    assert 40*Q(4,27)+23*Q(4,75) < Q(32,3)
    for c,want in (((2,),Q(3)),((4,),Q(9,2)),((4,2),Q(48,7)),((2,4,2),Q(55,6))):
        a,b = chern(c)
        assert 2*a-b == want
    assert 24*3+16*Q(9,2) == 144
    assert 16*3+16*Q(9,2) == 120


def admissible(choices,n):
    return (c for c in product(choices,repeat=n) if (2,2) not in set(zip(c,c[1:])))


def star_chern(b,c):
    n,q = determinant(c),determinant(c[1:])
    den = (b-1)*n-q
    order = 4*n*den
    # For discrepancies a_i, let t_i=1+a_i.  The tridiagonal third arm has
    # endpoint values t0 at the centre, 1 beyond the outer end; the other
    # two arms have value (t0+1)/2 each.  The centre satisfies (M t)_0=-1
    # with M the positive diagonal, negative adjacency matrix.
    t0 = Q(1,den)
    third = [Q(determinant(c[i+1:]),n)*t0+Q(determinant(c[:i]),n) for i in range(len(c))]
    k = (t0-1)*(b-2)+sum((t-1)*(w-2) for t,w in zip(third,c))
    c2 = len(c)+4-Q(1,order)
    return c2,k,order


def chain_scan():
    start = monotonic()
    best,count = (Q(0),()),0
    for n in range(1,7):
        weights = (2,4,5,6,8,12) if n < 6 else (2,4,5)
        for c in admissible(weights,n):
            if c > c[::-1]:
                continue
            c2,k = chern(c)
            h1 = (c2-k)/6-obstruction(c)
            best = max(best,(h1/(3*c2-k),c))
            count += 1
        print("chain length",n,"cumulative",count,"best",best,flush=True)
    assert count == 4608 and best == (Q(8,243),(2,))
    print("chain seconds",round(monotonic()-start,2))


def star_scan():
    start = monotonic()
    ratios = {}
    compatible = {}
    worst = (6,(2,))
    for b in (4,5,6,8):
        for n in range(1,4):
            for c in admissible((2,4,5,6),n):
                cov = c[::-1]+(2*b-2,)+c
                c2,k,order = star_chern(b,c)
                assert order == 2*determinant(cov)
                delta = 3*c2-k
                upper = (c2-k)/6-obstruction(cov)/2
                ratios[b,c] = upper/delta
                if b%2 == 0 and b>=6 and all(w in (2,6) for w in c):
                    compatible[b,c] = upper/delta
                    if (b,c) == worst:
                        penalty = upper-Q(8,243)*delta
    assert len(ratios) == 304 and len(compatible) == 20
    assert max(ratios,key=ratios.get) == (4,(2,))
    assert ratios[4,(2,)] == Q(35020,874503)
    assert {c for c in compatible if compatible[c] > Q(8,243)} == {worst}
    assert penalty == Q(23365,529254)
    assert Q(8,243)*640+5*penalty < Q(64,3) < Q(8,243)*640+6*penalty
    print("stars",len(ratios),"maximum",ratios[4,(2,)],"eight-cell penalty",penalty,
          "seconds",round(monotonic()-start,2))


if __name__ == "__main__":
    scalar_checks()
    star_scan()
    chain_scan()
