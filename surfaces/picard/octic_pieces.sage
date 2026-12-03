# For a chosen degree per isotypic piece (argv: NAME chi=d ...), print the unique characteristic
# polynomial of Frobenius at every prime, its Tate roots, and the Artin-Tate class
# -(2 p^n - t_n) of the K3 quotient when the piece has exactly two non-Tate roots (NINE.md, Lemma N3).
# Usage: sage octic_pieces.sage 8c 00=2 S=3 D=3 SD=3
import json, os, sys
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
data = json.load(open(os.path.join(HERE, 'octic_twisted.json')))
load(os.path.join(HERE, 'octic_charpoly_lib.sage'))
name = sys.argv[1]
degs = dict(a.split('=') for a in sys.argv[2:])
out = {}
for chi, d in degs.items():
    d = int(d)
    primes = sorted({int(k.split('^')[0]) for k in data[name]})
    out[chi] = {}
    for p in primes:
        s = power_sums(name, chi, p)
        c = candidates(s, p, d)
        if not c or len(c) != 1:
            print(name, chi, p, 'undetermined' if c is None else f'{len(c)} candidates')
            continue
        P = c[0]
        Q = R(P(p * x) / p^d)
        tate, orders, rest = 0, [], R(1)
        for f, mu in Q.factor():
            if f.is_cyclotomic():
                tate += f.degree() * mu
                orders.append(f.is_cyclotomic(certificate=True))
            else:
                rest *= f^mu
        info = f"{name} {chi} p={p}: {P.factor()}  Tate={tate}"
        rec = {'charpoly': str(P), 'tate': int(tate)}
        if rest.degree() == 2:
            # all Tate classes of the K3 quotient have quadratic Galois characters: n = 2 kills them
            # (correction of reviews/nine-picard: the complement of the piece can have eigenvalue -p)
            n = lcm(orders + [2])
            q2 = R(rest(x / p) * p^2)
            a_, b_ = -q2[1] / q2[2], q2[0] / q2[2]
            s_prev, s_cur = QQ(2), a_
            for _ in range(n - 1):
                s_prev, s_cur = s_cur, a_ * s_cur - b_ * s_prev
            tn = ZZ(s_cur)   # exact power sum of the two non-Tate roots
            val = 2 * p^n - tn
            info += f"  n={n} 2q-t={val} class={-val.squarefree_part()}"
            rec['artin_tate_class'] = int(-val.squarefree_part())
        print(info)
        out[chi][int(p)] = rec
json.dump(out, open(os.path.join(HERE, f'octic_pieces_{name}.json'), 'w'), indent=1)
