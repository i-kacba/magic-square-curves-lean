"""Independent check of the Jacobians in pencils.json by point counts.

For each genus-one record of Theorem P3, the curve Y over Q is the (Z/2)^r-cover of P^1 obtained by adjoining
square roots of ratios of the restricted cell forms (kind L: four linear forms on the line, r = 3; kind K: the two
transversal quadratic forms on the conic, r = 2). Its number of points over F_p on the smooth model is counted
fibre by fibre (unramified fibres: prod (1 + chi(g_i)); ramified fibres: the same over a basis of the ratios
that are units there) and compared with #E(F_p) = p + 1 - a_p for the Weierstrass model in pencils.json.
A genus-one curve over F_p and its Jacobian have the same number of points.
Run:  .venv/bin/python search/linear-sections/check_jacobians.py
"""
import json
import os

import sympy as sp
import cypari2

from ls_common import HERE, lform

pari = cypari2.Pari()
t, u = sp.symbols('t u')
PRIMES = [101, 103, 107, 109, 113, 127]


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def binary_coeffs(f, p):
    P = sp.Poly(sp.expand(f), t, u)
    d = P.total_degree()
    return [int(P.coeff_monomial(t**(d - k) * u**k)) % p for k in range(d + 1)], d


def eval_binary(c, a, b, p):
    d = len(c) - 1
    return sum(c[k] * pow(a, d - k, p) * pow(b, k, p) for k in range(d + 1)) % p


def divide_by_root(c, a, b, p):
    """Divide the binary form with coefficients c (degree d) by (b t - a u), which vanishes at (a:b)."""
    # convert to a polynomial in one variable on a chart and use synthetic division
    d = len(c) - 1
    if b % p != 0:
        # chart u = 1: f(t, 1) = sum c_k t^(d-k); root t = a/b
        r = a * pow(b, -1, p) % p
        poly = c[:]  # leading t^d
        q = []
        acc = 0
        for coef in poly:
            acc = (acc * r + coef) % p
            q.append(acc)
        assert q[-1] == 0
        q = q[:-1]  # coefficients of the quotient by (t - r), degree d - 1
        # (b t - a u) = b (t - r u): divide by b
        inv = pow(b, -1, p)
        return [x * inv % p for x in q]
    else:
        # root (1:0): f divisible by u; (b t - a u) = -a u
        assert c[0] % p == 0
        inv = pow(-a, -1, p)
        return [x * inv % p for x in c[1:]]


def valuation_and_unit(c, a, b, p):
    v = 0
    while len(c) > 1 and eval_binary(c, a, b, p) == 0:
        c = divide_by_root(c, a, b, p)
        v += 1
    if len(c) == 1 and c[0] == 0:
        raise ValueError
    return v, c


def count_points(forms, p):
    """forms: binary forms f_0..f_r of equal degree; Y = cover adjoining sqrt(f_i / f_0), i = 1..r."""
    cs = [binary_coeffs(f, p)[0] for f in forms]
    pts = [(x, 1) for x in range(p)] + [(1, 0)]
    total = 0
    for a, b in pts:
        vals = []
        for c in cs:
            v, unit = valuation_and_unit(c, a, b, p)
            vals.append((v, eval_binary(unit, a, b, p)))
        # ratios g_i = f_i / f_0 with parity of valuation and unit value
        ratios = [((vals[i][0] - vals[0][0]) % 2, vals[i][1] * pow(vals[0][1], -1, p) % p) for i in range(1, len(vals))]
        odd = [g for g in ratios if g[0] == 1]
        even = [g for g in ratios if g[0] == 0]
        if odd:
            g0 = odd[0]
            # g * g0 for odd g has even valuation; its unit part is the product of unit parts (up to an even
            # power of the uniformiser)
            units = [g[1] for g in even] + [g[1] * g0[1] % p for g in odd[1:]]
        else:
            units = [g[1] for g in ratios]
        n = 1
        for x in units:
            n *= (1 + legendre(x, p))
        total += n
    return total


def main():
    d = json.load(open(os.path.join(HERE, 'pencils.json')))
    out = []
    bad = 0
    for r in d['records']:
        if r.get('genus') != 1 or 'jacobian' not in r:
            continue
        if r['construction'].startswith('L'):
            # four linear forms: class representatives on the line
            from planes import line_basis
            m_, S_, D_ = sp.symbols('m S D')
            eq = sp.sympify(r['plane_image'].split('=')[0], locals={'m': m_, 'S': S_, 'D': D_})
            Lv = [int(eq.coeff(m_)), int(eq.coeff(S_)), int(eq.coeff(D_))]
            P, Q = line_basis(Lv)
            reps = [tuple(cl[0]) for cl in r['zero_classes']]
            forms = [sp.expand(lform(c, P) * t + lform(c, Q) * u) for c in reps]
        else:
            forms = [u**2] + [sp.sympify(x) for x in r['transversal_forms_on_conic']]
        E = pari.ellinit([int(sp.Rational(x)) for x in r['jacobian']['weierstrass']])
        res = []
        for p in PRIMES:
            if any(sp.Poly(f, t, u).total_degree() == 0 for f in forms):
                continue
            disc = pari.ellglobalred(E)[0]
            if int(disc) % p == 0:
                continue
            try:
                ny = count_points(forms, p)
            except ValueError:
                continue
            ne = p + 1 - int(pari.ellap(E, p))
            res.append((p, ny, ne))
            if ny != ne:
                bad += 1
        out.append({'config': r['config'], 'plane_image': r['plane_image'], 'counts': res})
        print(r['config'], r['construction'][:2], r['plane_image'][:40], res, flush=True)
    print('mismatches:', bad)
    with open(os.path.join(HERE, 'check_jacobians.json'), 'w') as fh:
        json.dump({'mismatches': bad, 'records': out}, fh, indent=1)


if __name__ == '__main__':
    main()
