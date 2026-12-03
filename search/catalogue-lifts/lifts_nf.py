"""lifts_core for plane curves over a number field K (members of the even families with an
irrational parameter, and the conic components of the split member p = 1).  Same genus rule and
algorithm; the constants kappa_E live in K^*/K^*2.

Assumptions, not checked here:
  * the input curve is geometrically integral (no absolute-irreducibility certificate);
  * it has a valid projection in the chart m = 1 (the dehomogenised equation involves y = D/m), so a
    cell line or another degenerate input is not accepted;
  * no cell form vanishes identically on it.
The reported constant rank over K is exact under these hypotheses; the list of non-square constants is a
sample of at most six and need not determine the field of definition.  Centres of places and singular
points are not described (only degrees and contact orders).
"""
import itertools

from sage.all import (PolynomialRing, FunctionField, matrix, GF, prod)

from lifts_core import CELLS, mask, canon_set


class CurveNF:
    def __init__(self, F, K, name=''):
        self.name, self.K = name, K
        RK = PolynomialRing(K, 'm,S,D')
        m, S, D = RK.gens()
        F = RK(F)
        self.F = F / F.lc()
        self.d = F.degree()
        Kx = FunctionField(K, 'x')
        x = Kx.gen()
        Ry = PolynomialRing(Kx, 'y')
        y = Ry.gen()
        L = Kx.extension(self.F(Kx(1), x, y), 'y')
        self.L = L
        self.coords = [L(1), L(x), L.gen()]
        self.genus = int(L.genus())
        self.lc = {c: self.coords[0] + c[0] * self.coords[1] + c[1] * self.coords[2] for c in CELLS}
        self.vanishing = [c for c in CELLS if self.lc[c] == 0]
        places = []
        for c in CELLS:
            for P in self.lc[c].divisor().support():
                if P not in places:
                    places.append(P)
        self.places = places
        self.place_info = []
        for P in places:
            w = min(int(c.valuation(P)) for c in self.coords if c != 0)
            self.place_info.append({'degree': int(P.degree()),
                                    'valuations': {c: int(self.lc[c].valuation(P)) - w for c in CELLS}})
        self._cache = {}

    def parity_vector(self, E):
        return [sum(info['valuations'][c] for c in E) % 2 for info in self.place_info]

    def principal(self, E):
        key = tuple(sorted(E))
        if key in self._cache:
            return self._cache[key]
        f = prod(self.lc[c] for c in E)
        dd = f.divisor().dict()
        if any(v % 2 for v in dd.values()):
            res = None
        else:
            DG = self.L.divisor_group()
            H = DG(0)
            for P, v in dd.items():
                H += (v // 2) * P.divisor()
            B = (-H).basis_function_space()
            if not B:
                res = (False, None)
            else:
                kappa = f / B[0] ** 2
                kappa = self.K(kappa.element().list()[0]) if hasattr(kappa, 'element') else self.K(kappa)
                res = (True, kappa)
        self._cache[key] = res
        return res


def lift_record_nf(C, A):
    A = tuple(A)
    Ae = [c for c in A if c not in C.vanishing]
    n = len(Ae)
    c0 = Ae[0]
    basis = [(c0, c) for c in Ae[1:]]
    vecs = [C.parity_vector(E) for E in basis]
    branch = [i for i in range(len(C.places))
              if len({C.place_info[i]['valuations'][c] % 2 for c in Ae}) > 1]
    b = sum(C.place_info[i]['degree'] for i in branch)
    M = matrix(GF(2), vecs)
    k_div = int(M.rank())
    ker = [list(v) for v in M.left_kernel().basis()]
    elems = []
    for coeffs in itertools.product((0, 1), repeat=len(ker)):
        if not any(coeffs):
            continue
        v = [0] * len(basis)
        for a, kv in zip(coeffs, ker):
            if a:
                v = [(x + int(y)) % 2 for x, y in zip(v, kv)]
        E = set()
        for bit, pair in zip(v, basis):
            if bit:
                E ^= set(pair)
        res = C.principal(tuple(sorted(E)))
        if res[0]:
            elems.append(res[1])
    npr = len(elems) + 1
    dim_pr = npr.bit_length() - 1
    assert 2 ** dim_pr == npr
    k = (n - 1) - dim_pr
    nonsq = [kp for kp in elems if not kp.is_square()]
    # F2-rank of the constants in K^*/K^*2 = log2(#classes); squares form a subgroup
    rank_const = (len(elems) + 1).bit_length() - 1 - ((len(elems) - len(nonsq) + 1).bit_length() - 1)
    genus = (4 + 2 ** k * (4 * C.genus - 4) + 2 ** k * b) // 4
    return {'cells': [list(c) for c in A], 'n_cells': len(A), 'mask': mask(A),
            'orbit_rep': [list(c) for c in canon_set(A)], 'g_B': C.genus, 'k': k, 'k_div': k_div,
            'b': b, 'genus': genus, 'components': 2 ** (n - 1 - k),
            'constants_rank_over_K': rank_const,
            'nonsquare_constants': sorted({str(kp) for kp in nonsq})[:6]}
