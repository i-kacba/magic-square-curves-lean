"""Set-up of the hourglass surface 7f as an abelian cover of P^1 x P^1 (hourglass track).

Geometric statements only (over an algebraic closure of Q).  Model (derived in seven/hourglass/REPORT.md, section 1):
    K(X_7f) = K(u1, u2)(W, s, t),
    W^4 = (u1 - 1)(u1^2 + u1 + 1)^3 * u2^3 (u2 - 1)^3 (u2^2 + u2 + 1),
    s^2 = (u1 - w)(u1 - 1)(u2 - w)(u2 - 1),       t^2 = (u1 - w^2)(u1 - 1)(u2 - w^2)(u2 - 1),
w a primitive cube root of unity.  X_7f -> P^1 x P^1 is Galois with group G = Z/4 x Z/2 x Z/2 (characters of the
Kummer generators W, s, t), branched along the eight lines u1 in B1 = {oo, 1, w, w^2}, u2 in B2 = {0, 1, w, w^2}.

This script computes from the valuations alone:
  1. the inertia element of each branch line (as an element of Z/4 x Z/2 x Z/2);
  2. for each of the 16 crossings: number of points of X' above it and the cyclic quotient singularity type;
  3. the two curves H1, H2 (the G-covers of P^1 obtained by restriction) and their genera;
  4. p_g of X' = (H1 x H2)/G from eigen-1-forms (correct pairing), and the Chern numbers of the resolution;
  5. the special fibres of the two isotrivial fibrations: multiplicity, genus, singular points on them.
Run:  REPO/.venv/bin/python seven/hourglass/scripts/setup.py
"""
from fractions import Fraction as Fr
from itertools import product
from math import gcd, floor, ceil

# valuations (vW4, vs2, vt2) of W^4, s^2, t^2 along each line; at infinity the valuation is -degree.
B1 = {'oo': (-7, -2, -2), '1': (1, 1, 1), 'w': (3, 1, 0), 'w2': (3, 0, 1)}      # lines u1 = b
B2 = {'0': (3, 0, 0), '1': (3, 1, 1), 'w': (1, 1, 0), 'w2': (1, 0, 1)}           # lines u2 = b'
# check u2 = oo is not branched: degrees of W^4, s^2, t^2 in u2 are 8, 2, 2
assert (8 % 4, 2 % 2, 2 % 2) == (0, 0, 0)

def inertia(v):
    return (v[0] % 4, v[1] % 2, v[2] % 2)

def add(a, b):
    return ((a[0] + b[0]) % 4, (a[1] + b[1]) % 2, (a[2] + b[2]) % 2)

def mul(k, a):
    return ((k * a[0]) % 4, (k * a[1]) % 2, (k * a[2]) % 2)

def order(a):
    for k in (1, 2, 4):
        if mul(k, a) == (0, 0, 0):
            return k

def neg(a):
    return mul(3, a)

G = list(product(range(4), range(2), range(2)))
gam1 = {b: inertia(v) for b, v in B1.items()}
gam2 = {b: inertia(v) for b, v in B2.items()}
print("1. inertia elements (Z/4 x Z/2 x Z/2):")
print("   lines u1 = b:", gam1)
print("   lines u2 = b':", gam2)
tot1 = (0, 0, 0); tot2 = (0, 0, 0)
for g in gam1.values(): tot1 = add(tot1, g)
for g in gam2.values(): tot2 = add(tot2, g)
assert tot1 == (0, 0, 0) and tot2 == (0, 0, 0) and all(order(g) == 4 for g in list(gam1.values()) + list(gam2.values()))
matching = {b: [bb for bb in B2 if gam2[bb] == neg(gam1[b])] for b in B1}
print("   matching (inertia of u2-line = inverse of u1-line):", matching)

def subgroup(gens):
    S = {(0, 0, 0)}
    changed = True
    while changed:
        changed = False
        for x in list(S):
            for g in gens:
                y = add(x, g)
                if y not in S:
                    S.add(y); changed = True
    return S

print("2. crossings: points above, singularity")
nodes = quarter = other = 0
for b, b2 in product(B1, B2):
    g1, g2 = gam1[b], gam2[b2]
    img = subgroup([g1, g2])
    npts = len(G) // len(img)
    # local group (Z/4)^2 (meridian lattice mod 4, both meridians of order 4) -> img; kernel K;
    # the singularity is C^2 / (Z/4)^2 / K -> quotient by the image group acting by (i^a, i^c) on (xi, eta)
    # stabiliser = {(a, c) mod 4 : a g1 + c g2 = 0} acts on the 4th roots (xi, eta) of the two local equations;
    # the point is C^2/(Z/4)^2 * ... ; equivalently X' is locally C^2 / H with H = {(a,c): a g1 + c g2 = 0}
    # acting on (xi, eta) by (i^a, i^c) -> its image in GL2 modulo the full (Z/4)^2 gives the local cover.
    H = [(a, c) for a in range(4) for c in range(4) if add(mul(a, g1), mul(c, g2)) == (0, 0, 0)]
    # X' locally = (xi,eta)-plane / H ; H contains reflections iff some (a,0) or (0,c) != 0 lies in H
    refl = [h for h in H if (h[0] == 0) != (h[1] == 0)]
    assert not refl, "unexpected pseudo-reflections"
    if len(H) == 1:
        typ = "smooth"
    elif len(H) == 2:
        typ = "A1 (node)"; nodes += npts
    elif len(H) == 4 and (1, 1) in H:
        typ = "1/4(1,1)"; quarter += npts
    elif len(H) == 4 and (1, 3) in H:
        typ = "1/4(1,3) = A3"; other += npts
    else:
        typ = f"group {H}"; other += npts
    print(f"   ({b:>2},{b2:>2}): {npts} points, {typ}")
print(f"   total: {nodes} nodes, {quarter} points 1/4(1,1), {other} other")
assert (nodes, quarter, other) == (24, 16, 0)

# 3./4. eigen-1-forms on H1 (over P^1_u1) and H2 (over P^1_u2): forms g(u) W^a s^b t^c du (using only the
# u-part of the valuations), counted per character (a,b,c).
def h0K(data, a, b, c, inf_key):
    sumk = 0
    for p, v in data.items():
        if p == inf_key:
            continue
        r = Fr(a * v[0], 4) + Fr(b * v[1], 2) + Fr(c * v[2], 2)
        n = floor(r); f = r - n
        sumk += n + (1 if f > 0 else 0)
    v = data[inf_key] if inf_key in data else (0, 0, 0)
    rx = Fr(a * v[0], 4) + Fr(b * v[1], 2) + Fr(c * v[2], 2)
    bound = sumk + rx - 1
    return max(0, ceil(bound))  # number of degrees 0..ceil(bound)-1

H1data = dict(B1)
H2data = dict(B2); H2data['oo'] = (-8, -2, -2)
h1 = {(a, b, c): h0K(H1data, a, b, c, 'oo') for a, b, c in G}
h2 = {(a, b, c): h0K(H2data, a, b, c, 'oo') for a, b, c in G}
g1, g2 = sum(h1.values()), sum(h2.values())
print("3. genus(H1) =", g1, " genus(H2) =", g2)
assert g1 == 9 and g2 == 9
# the X'-cover pairs character chi of H1 with chi of H2 under W = W2/W1-type generator: the W-exponent enters
# with opposite signs (u1-valuations of W^4 are those of A^{-1}); in the model above the u1-part already carries
# the inverse, so 2-forms of X' are products of eigenforms with the SAME index (a, b, c).
pg = sum(h1[x] * h2[x] for x in G)
print("4. p_g(X') =", pg)
assert pg == 7
K2 = Fr(2 * (2 * g1 - 2) * (2 * g2 - 2), 16) - quarter * Fr(1, 1)   # each 1/4(1,1) point lowers K^2 by 1
e = Fr((2 - 2 * g1) * (2 - 2 * g2), 16) + nodes * (2 - Fr(1, 2)) + quarter * (2 - Fr(1, 4))
print("   resolution: K^2 =", K2, " c2 =", e, " chi(O) =", (K2 + e) / 12, " (seven-square surface: 16, 80, 8)")
assert (K2, e) == (16, 80)

print("5. special fibres (reduced fibre over a branch point b = H_other / <gamma_b>, multiplicity 4):")
for name, gam, other_gam, other_data, other_inf in (("u1", gam1, gam2, H2data, 'oo'), ("u2", gam2, gam1, H1data, 'oo')):
    for b, g in gam.items():
        cyc = subgroup([g])
        # points of the other curve fixed by g: those over branch points b' with g in <gamma_b'>, i.e. same
        # cyclic group (fixed by all of <g>, ramification 4) ; fixed by 2g only: the other points over branch points
        f4 = sum(4 for bb, gg in other_gam.items() if subgroup([gg]) == cyc)
        f2 = 16 - f4   # all 16 ramification points are fixed by the involution 2g = (2,0,0)
        # Riemann-Hurwitz for H -> H/<g> (order 4): 2*9-2 = 4(2g'-2) + 3 f4 + 1*f2
        gq = Fr(16 - 3 * f4 - f2 + 8, 8)
        print(f"   fibre {name} = {b}: genus {gq}, through {f4} points 1/4(1,1) and {f2 // 2} nodes")
