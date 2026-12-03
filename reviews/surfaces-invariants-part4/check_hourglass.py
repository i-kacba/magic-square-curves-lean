"""Independent product-quotient jet calculation, using the scalar resolution chart."""
from functools import cache
from itertools import product
from math import comb

from flint import nmod_mat, nmod_poly
from sympy import nextprime


def splitting_prime():
    p = 50
    while True:
        p = int(nextprime(p))
        if p % 12 != 1:
            continue
        sq = {a*a % p: a for a in range(1, (p+1)//2)}
        omega = next(a for a in range(2, p) if (a*a+a+1) % p == 0)
        roots = (1, omega, omega*omega % p)
        local = {}
        for factor, label in product((1, 2), range(4)):
            u = roots[label] if label < 3 else 1
            ls = [(u-z) % p or 1 for z in roots] if label < 3 else ([1]*3 if factor == 1 else [-z % p for z in roots])
            unit_u = u if label < 3 else 1
            power_u = unit_u if factor == 2 else 1
            v2 = power_u
            for l in ls:
                v2 = (v2*l) % p
            if v2 not in sq:
                break
            v = sq[v2]
            hs2 = [power_u*l*v % p for l in ls]
            if not all(q in sq for q in hs2):
                break
            local[factor, label] = (v, [sq[q] for q in hs2])
        if len(local) == 8:
            return p, roots, local


P, ROOTS, LOCAL = splitting_prime()
CHARS = list(product(range(2), range(8)))


def char_inverse(chi):
    parity, signs = chi
    return (parity ^ (signs.bit_count() % 2), signs)


def factors(factor, label):
    # Each entry describes valuation in w, leading coefficient, and relative
    # linear unit 1 + uz in z=w^4, for u first and then u-lambda.
    if label < 3:
        lam = ROOTS[label]
        return [(0, lam, pow(lam, -1, P))] + [
            (4, 1, 0) if j == label else (0, (lam-r) % P, pow((lam-r) % P, -1, P))
            for j, r in enumerate(ROOTS)
        ], (3, 4)
    if factor == 1:
        return [(-4, 1, 0)] + [(-4, 1, -r % P) for r in ROOTS], (-5, -4)
    return [(4, 1, 0)] + [(0, -r % P, pow(-r % P, -1, P)) for r in ROOTS], (3, 4)


def powered_factors(factor, chi):
    parity, signs = chi
    bits = [(signs >> j) & 1 for j in range(3)]
    total = sum(bits)
    # Exponents are expressed in quarters.
    return [(factor-1)*(2*parity+3*total)] + [2*parity+total+2*b for b in bits]


def order(factor, label, chi, degree):
    units, du = factors(factor, label)
    number = sum(u[0]*e for u, e in zip(units, powered_factors(factor, chi)))
    assert number % 4 == 0
    return number//4 + degree*du[0]


@cache
def basis(factor, chi, degree):
    finite = range(3 if factor == 1 else 4)
    poles = [order(factor, lab, chi, degree)//4 for lab in finite]
    if factor == 1:
        max_degree = sum(poles) + order(factor, 3, chi, degree)//4
        denominators = (0, *poles)
    else:
        unramified_infinity = -sum(powered_factors(factor, chi))//4 - 2*degree
        max_degree = sum(poles) + unramified_infinity
        denominators = (poles[3], *poles[:3])
    return denominators, range(max(0, max_degree+1))


@cache
def unit_pow(slope, exponent_quarters, precision):
    coeffs = [1]
    exponent = exponent_quarters * pow(4, -1, P) % P
    for j in range(1, precision):
        coeffs.append(coeffs[-1]*(exponent-j+1)*slope*pow(j, -1, P) % P)
    return nmod_poly(coeffs, P)


@cache
def jets(factor, label, chi, degree, j, m):
    units, (dw, leading_d) = factors(factor, label)
    parity, signs = chi
    v, hs = LOCAL[factor, label]
    lead = pow(leading_d, degree, P)*pow(v, parity, P) % P
    for i, h in enumerate(hs):
        if signs & (1 << i):
            lead = lead*h % P
    den, _ = basis(factor, chi, degree)
    powers = [4*((j if i == 0 else 0)-n) for i, n in enumerate(den)]
    val = order(factor, label, chi, degree) + sum(u[0]*n for u, n in zip(units, powers))//4
    assert val >= 0
    precision = max(0, (3*m - val)//4 + 1)
    if not precision:
        return []
    result = nmod_poly([lead], P)
    for unit, c, e in zip(units, powers, powered_factors(factor, chi)):
        _, constant, slope = unit
        result *= pow(constant, c//4, P) * unit_pow(slope, c+e, precision)
        result = result.truncate(precision)
    return [(val+4*k, int(coef)) for k, coef in enumerate(result.coeffs()) if coef]


def representative_signs(label1, label2):
    label_sign = (1, 2, 4, 7)
    relative = label_sign[label1] ^ label_sign[label2]
    subgroup = {0, 7, relative, 7 ^ relative}
    return [s for s in range(8) if s == min(s ^ z for z in subgroup)]


def check_degree(m):
    for factor, degree in product((1, 2), range(m+1)):
        expected = 1 if degree == 0 else 9 if degree == 1 else 8*(2*degree-1)
        assert sum(len(basis(factor, c, degree)[1]) for c in CHARS) == expected
    columns = []
    for a, chi in product(range(m+1), CHARS):
        chi2 = char_inverse(chi)
        for j, k in product(basis(1, chi, a)[1], basis(2, chi2, m-a)[1]):
            columns.append((a, chi, chi2, j, k))
    if not columns:
        return (0, 0, 0)
    matrices = {2: [], 4: []}
    point_count = {2: 0, 4: 0}
    for l1, l2 in product(range(4), repeat=2):
        r = 4 if l1 == l2 else 2
        for sign in representative_signs(l1, l2):
            point_count[r] += 1
            rows = {}
            for col, (a, chi, chi2, j, k) in enumerate(columns):
                phase = -1 if (chi2[1] & sign).bit_count() % 2 else 1
                for (i1, c1), (i2, c2) in product(jets(1, l1, chi, a, j, m), jets(2, l2, chi2, m-a, k, m)):
                    e1, e2 = i1+a, i2+m-a
                    total = e1+e2
                    assert total % r == 0
                    height = m-total//r
                    # The coefficient of (dq/q)^(m-i) ds^i on the chart
                    # q=w1^r, s=w2/w1 has the indicated binomial factor.
                    for i in range(min(height, m-a+1)):
                        row = rows.setdefault((e1, e2, i), [0]*len(columns))
                        row[col] = phase*c1*c2*comb(m-a, i) % P
            matrices[r].extend(rows.values())
    assert point_count == {2: 24, 4: 16}
    nullity = {r: len(columns)-nmod_mat(len(rows), len(columns), sum_rows(rows), P).rank()
               for r, rows in matrices.items()}
    return len(columns), nullity[2], nullity[4]


def sum_rows(rows):
    return [entry for row in rows for entry in row]


if __name__ == '__main__':
    print('splitting prime', P)
    expected = [(0, 0, 0), (9, 3, 0), (32, 0, 0), (104, 5, 0), (160, 0, 0), (376, 8, 0)]
    for m, target in enumerate(expected, 1):
        result = check_degree(m)
        assert result == target, (m, result, target)
        print(m, result, flush=True)
