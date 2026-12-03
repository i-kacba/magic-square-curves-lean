# Characteristic polynomials of Frobenius on H^2(Ytilde_T)^- from the traces of
# frobenius.py, Tate classes, and the Artin-Tate discriminant classes.
#
# For each label T (d = 6 - n3) and prime p: Newton's identities give the
# elementary symmetric functions e_1..e_m from the traces a_{p^k}, k <= m; the
# functional equation e_{d-k} = eps * p^(d-2k) * e_k gives the rest.  A
# candidate (eps = +-1) is kept iff its coefficients are integers, all roots
# have absolute value p, and it reproduces every further trace computed.
# The number of roots p*zeta (zeta a root of unity) is the rank of the
# anti-invariant part of NS(Ytilde_T over F_p-bar) (Tate's conjecture, known
# for K3 surfaces in odd characteristic), so
#     rho(Ytilde_T over F_p-bar) = 16 + n3 + #{roots p*zeta}.
# If exactly two roots alpha, alpha-bar are not of this form, then over
# F_{p^n} (n = lcm of the orders of the zeta's) Artin-Tate gives
#     |Br| * |disc NS| = 2 p^n - (alpha^n + alpha-bar^n),
# and |Br| is a square, so disc NS(Ytilde_T over F_p-bar) = -(2p^n - t_n) mod squares.
#
# Usage: sage charpoly.sage   (reads frobenius_traces.json, writes charpolys.json)
import json, os, sys
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
sys.path.insert(0, HERE)
from grid import ROMAN, bremner_label, triples_in
from itertools import combinations

reps = {}
for c in combinations(range(9), 6):
    reps.setdefault(bremner_label(set(c)), c)
n3 = {lab: len(triples_in(set(reps[lab]))) for lab in ROMAN}

data = json.load(open(os.path.join(HERE, 'frobenius_traces.json')))
traces = {}
for key, row in data.items():
    p, k = map(int, key.split('^'))
    for lab, t in row.items():
        traces.setdefault(lab, {}).setdefault(p, {})[k] = Integer(t)

R.<x> = QQ[]


def candidates(d, p, tr):
    m = d // 2
    if any(k not in tr for k in range(1, m + 1)):
        return None
    e = [QQ(1)]
    for k in range(1, m + 1):
        s = sum((-1)^(i - 1) * e[k - i] * tr[i] for i in range(1, k + 1))
        e.append(s / k)
    out = []
    for eps in (1, -1):
        E = list(e) + [None] * (d - m)
        ok = True
        for k in range(m + 1, d + 1):
            E[k] = eps * p^(2 * k - d) * E[d - k]
        if d % 2 == 0 and eps == -1 and E[m] != 0:
            ok = False      # middle coefficient must satisfy e_m = -e_m
        if not ok or any(c not in ZZ for c in E):
            continue
        P = sum((-1)^k * E[k] * x^(d - k) for k in range(d + 1))
        # exact: every root has absolute value p (r * conj(r) = p^2 in QQbar)
        rts = P.roots(QQbar)
        if any(r * r.conjugate() != p^2 for r, _ in rts):
            continue
        # every extra trace must agree (exact power sums)
        agree = all(sum(mult * r^k for r, mult in rts) == t for k, t in tr.items() if k > m)
        if agree:
            out.append(P)
    return out


def analyse(P, p):
    d = P.degree()
    Q = R(P(p * x) / p^d)
    tate = 0
    orders = []
    rest = R(1)
    for f, mult in Q.factor():
        if f.is_cyclotomic():
            nord = f.is_cyclotomic(certificate=True)
            tate += f.degree() * mult
            orders.append(nord)
        else:
            rest *= f^mult
    info = {'charpoly': str(P), 'factored': str(P.factor()), 'tate_roots': int(tate)}
    if rest.degree() == 2:
        n = lcm(orders) if orders else 1
        q2 = R(rest(x / p) * p^2)
        a_, b_ = -q2[1] / q2[2], q2[0] / q2[2]
        s_prev, s_cur = QQ(2), a_
        for _ in range(n - 1):
            s_prev, s_cur = s_cur, a_ * s_cur - b_ * s_prev
        tn = ZZ(s_cur)   # exact power sum of the two non-Tate roots
        val = 2 * p^n - tn
        info['artin_tate'] = {'n': int(n), 't_n': int(tn), '2q-t': int(val),
                              'disc_class': int(-squarefree_part(val))}
    return info


result = {}
for lab in ROMAN:
    d = 6 - n3[lab]
    rows = {}
    for p in sorted(traces[lab]):
        c = candidates(d, p, traces[lab][p])
        if c is None:
            continue
        rows[int(p)] = [analyse(P, p) for P in c]
    result[lab] = {'n3': int(n3[lab]), 'd': int(d), 'primes': rows}
    rho_up = None
    line = []
    for p, cs in rows.items():
        if len(cs) == 1:
            r = 16 + n3[lab] + cs[0]['tate_roots']
            rho_up = r if rho_up is None else min(rho_up, r)
            at = cs[0].get('artin_tate')
            line.append(f"{p}:{r}" + (f"[{at['disc_class']}]" if at else ''))
        else:
            line.append(f"{p}:?{len(cs)}")
    result[lab]['rho_upper_from_single_prime'] = int(rho_up) if rho_up is not None else None
    print(f"{lab:5s} n3={n3[lab]} d={d} min rho_p={rho_up}  " + ' '.join(line))

json.dump(result, open(os.path.join(HERE, 'charpolys.json'), 'w'), indent=1, sort_keys=True)
