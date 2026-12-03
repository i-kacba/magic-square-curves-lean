"""Exact local solubility of y^2 = f(x, u) (f a binary form of even degree with integer
coefficients) over Q_p, by Hensel's lemma on residue classes of primitive (x, u).

A class (x, u) mod p^n is decided when v = v_p(f(x, u)) satisfies n - v >= 1 (p odd) or
n - v >= 3 (p = 2) for every lift: then f(x, u) = p^v w with the unit w fixed mod p (mod 8), and
it is a p-adic square iff v is even and w is a square mod p (w = 1 mod 8).  Classes with larger
valuation are refined (n -> n + 1).  Returns True (a soluble class found), False (all classes
decided insoluble) or None (depth limit reached).
"""


def _is_unit_square(w, p):
    if p == 2:
        return w % 8 == 1
    return pow(w % p, (p - 1) // 2, p) == 1


def _val(n, p):
    if n == 0:
        return 10 ** 9
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def eval_form(coeffs, x, u):
    """coeffs: [a_d, ..., a_0] of f(x, u) = sum a_i x^i u^(d-i)."""
    d = len(coeffs) - 1
    return sum(c * x ** (d - k) * u ** k for k, c in enumerate(coeffs))


def locally_soluble(coeffs, p, max_depth=12):
    need = 3 if p == 2 else 1
    # primitive points of P^1(Z_p): (x, 1) with x in Z_p, and (1, u) with u in pZ_p
    stack = [((x0, 1), 1) for x0 in range(p)] + [((1, p * u0), 2) for u0 in range(p)]
    # each entry: a residue class given by a representative (x, u) modulo p^n
    while stack:
        (x, uu), n = stack.pop()
        if n > max_depth:
            return None
        val = eval_form(coeffs, x, uu)
        v = _val(val, p)
        # decided if every lift has the same valuation and unit residue
        if v + need <= n:
            # check: changing (x, u) by multiples of p^n changes f by multiples of p^n,
            # which does not affect v and the unit mod p^need
            w = (val // p ** v)
            if v % 2 == 0 and _is_unit_square(w, p):
                return True
            continue
        # refine
        for t in range(p):
            if uu == 1 or (isinstance(uu, int) and uu % p != 0 and False):
                stack.append(((x + t * p ** n, uu), n + 1))
            else:
                stack.append(((x, uu + t * p ** n), n + 1))
    return False


def ls_everywhere(coeffs, primes):
    """Real solubility (some value positive somewhere) and p-adic for the given primes."""
    import itertools
    real = any(eval_form(coeffs, a, b) > 0 for a, b in itertools.product(range(-20, 21), repeat=2)
               if (a, b) != (0, 0)) or coeffs[0] > 0
    return real, {p: locally_soluble(coeffs, p) for p in primes}
