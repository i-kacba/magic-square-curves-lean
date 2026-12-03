# Characteristic polynomials of Frobenius on the isotypic pieces V_chi of H^2(Oct~_A)^-
# (A = 8a, 8b, 8c), from the twisted traces of octic_twisted.py.
#
# Power sums s_k(chi) = |Gamma|^-1 sum_g chi(g) tr(Frob^k o g).  For each candidate degree d
# and sign eps, Newton + functional equation give a candidate polynomial; it is kept iff its
# coefficients are integers, its roots have absolute value p, and it reproduces every power
# sum computed.  The degree d_chi is the one that is consistent at every prime (and the d_chi
# add up to dim H^2(Oct~)^- = 15 - t3).
# Output: per piece and prime, #Tate roots, hence lower bounds T_chi >= d_chi - #Tate(p).
R = PolynomialRing(QQ, 'x'); x = R.gen()
CC200 = ComplexField(200)
CHARS = {
    '8a': {'p': {'id': 1, 'D->-D': 1}, 'm': {'id': 1, 'D->-D': -1}},
    '8b': {'p': {'id': 1, 'S<->D': 1}, 'm': {'id': 1, 'S<->D': -1}},
    '8c': {'00': {'id': 1, 'S->-S': 1, 'D->-D': 1, 'S,D->-S,-D': 1},
           'S': {'id': 1, 'S->-S': -1, 'D->-D': 1, 'S,D->-S,-D': -1},
           'D': {'id': 1, 'S->-S': 1, 'D->-D': -1, 'S,D->-S,-D': -1},
           'SD': {'id': 1, 'S->-S': -1, 'D->-D': -1, 'S,D->-S,-D': 1}},
}
# h^{2,0} of each piece (holomorphic forms g(s,d) ds dd / w, g in <1, s, d>)
H20 = {'8a': {'p': 1, 'm': 2}, '8b': {'p': 1, 'm': 2},
       '8c': {'00': 0, 'S': 1, 'D': 1, 'SD': 1}}
DIM = {'8a': 9, '8b': 10, '8c': 11}


def power_sums(name, chi, p):
    rows = {}
    for key, tr in data[name].items():
        pp, k = map(int, key.split('^'))
        if pp != p:
            continue
        rows[k] = QQ(sum(CHARS[name][chi][g] * tr[g] for g in tr)) / len(tr)
    return rows


def candidates(s, p, d):
    K = max(s) if s else 0
    m = d // 2
    if any(k not in s for k in range(1, m + 1)):
        return None
    e = [QQ(1)]
    for k in range(1, min(K, d) + 1):
        e.append(sum((-1)^(i - 1) * e[k - i] * s[i] for i in range(1, k + 1)) / k)
    out = []
    for eps in (1, -1):
        E = [None] * (d + 1)
        for k in range(m + 1):
            E[k] = e[k]
        for k in range(m + 1, d + 1):
            E[k] = eps * p^(2 * k - d) * E[d - k]
        if d % 2 == 0 and eps == -1 and E[m] != 0:
            continue
        if any(c not in ZZ for c in E):
            continue
        # agreement with Newton for every computed k <= d
        if any(E[k] != e[k] for k in range(m + 1, min(K, d) + 1)):
            continue
        P = sum((-1)^k * E[k] * x^(d - k) for k in range(d + 1))
        rts = P.change_ring(CC200).roots()
        if any(abs(abs(r) - p) > 1e-20 for r, _ in rts):
            continue
        ok = True
        for k, t in s.items():
            if abs(sum(mu * r^k for r, mu in rts) - t) > 1e-8:
                ok = False
        if ok:
            out.append(P)
    return out


def tate(P, p):
    Q = R(P(p * x) / p^P.degree())
    n = 0
    for f, mu in Q.factor():
        if f.is_cyclotomic():
            n += f.degree() * mu
    return n


