# Test of Theorem F'' (PART2.md, section 1.4) on the nine-square surface V: all 126 coordinate
# projections V -> P^4 (five of the nine cells), all lines on the image quartic del Pezzo surfaces, and
# the ramification of the fields of the components of their preimages in V. V has good reduction at
# every p >= 5, so a component with h^0 = 1 (e.g. negative) must be defined over a field unramified
# outside {2, 3}. Auel-Singer (arXiv:2609.09351v1, section 4) describe the classes so obtained as
# defined over Q(i, sqrt 2, sqrt 3, sqrt 5).
# Usage (repository root): sage exotic/second/scripts/as_lines_batch.sage BATCH NBATCHES OUTFILE
#   e.g. sage exotic/second/scripts/as_lines_batch.sage 0 1 exotic/second/data/as_lines_all.jsonl
# Processes the five-sets P with index = BATCH mod NBATCHES (126 five-sets in lexicographic order).
# For each five-set: lines on the quartic del Pezzo X_P (two diagonal quadrics in P^4), computed by the
# minimal associated primes over Q of the zero-dimensional line ideal (each prime = one Galois orbit of
# lines, its residue field = the field of a line). For each line, the relation constants kappa of the
# four other cells; the components of the preimage in V are defined over K(sqrt kappa : kappa). The
# script reports the primes ramified in K (field discriminant) and the primes p at which some kappa has
# odd valuation at a prime of K above p (ramification of K(sqrt kappa)/K at odd p). Theorem F'' predicts
# no prime >= 5 for negative components. One JSON line per line orbit is appended to OUTFILE.
import itertools, json, sys

BATCH, NB, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 1          # random chart; rerun with another seed
ONLY = [int(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else None   # five-set indices
set_random_seed(SEED)
CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
Rm.<m, S, D> = QQ[]
LF = [m + i*S + j*D for (i, j) in CELLS]


def process(P):
    M = matrix(QQ, [[LF[c].monomial_coefficient(v) for v in (m, S, D)] for c in P])
    rel = M.left_kernel().basis_matrix()
    G = random_matrix(ZZ, 5, 5, x=-3, y=4)
    while G.det() == 0:
        G = random_matrix(ZZ, 5, 5, x=-3, y=4)
    R.<u1, u2, u3, v1, v2, v3> = PolynomialRing(QQ, order='lex')
    T.<s, t> = R[]
    Y = [s, t, u1*s + v1*t, u2*s + v2*t, u3*s + v3*t]
    X = [sum(G[a, b] * Y[b] for b in range(5)) for a in range(5)]
    eqs = []
    for row in rel.rows():
        f = sum(row[k] * X[k]^2 for k in range(5))
        eqs += [f.coefficient({s: 2, t: 0}), f.coefficient({s: 1, t: 1}), f.coefficient({s: 0, t: 2})]
    I = R.ideal(eqs)
    if I.dimension() != 0:
        return [{'five_set': [CELLS[c] for c in P], 'skipped': 'line ideal not zero-dimensional'}]
    rows3 = next(r for r in itertools.combinations(range(5), 3) if M.matrix_from_rows(r).det() != 0)
    Minv = M.matrix_from_rows(rows3).inverse()
    others = [c for c in range(9) if c not in P]
    res = []
    for Pi in I.minimal_associated_primes():
        # residue field: a primitive element and its minimal polynomial
        while True:
            ell = sum(ZZ.random_element(-5, 6) * g for g in R.gens())
            S2.<w> = PolynomialRing(QQ)
            Rz = PolynomialRing(QQ, ['zz'] + [str(g) for g in R.gens()], order='lex')
            zz = Rz.gen(0)
            Pz = Rz.ideal([Rz(str(g)) for g in Pi.gens()] + [zz - Rz(str(ell))])
            E = Pz.elimination_ideal([Rz.gen(k) for k in range(1, 7)])
            f = E.gens()[0]
            fpoly = S2(str(f).replace('zz', 'w'))
            if fpoly.is_irreducible() and fpoly.degree() == Pi.vector_space_dimension():
                break
        K = QQ if fpoly.degree() == 1 else NumberField(fpoly / fpoly.leading_coefficient(), 'a')
        RK = R.change_ring(K)
        pt = RK.ideal([RK(g) for g in Pi.gens()]).variety()[0]
        vals = [pt[g] for g in R.gens()]
        U1, U2, U3, W1, W2, W3 = vals
        Pk.<x, y> = K[]
        Yv = [x, y, U1*x + W1*y, U2*x + W2*y, U3*x + W3*y]
        Xv = [sum(K(G[a, b]) * Yv[b] for b in range(5)) for a in range(5)]
        mSD = Minv.change_ring(K) * vector(Pk, [Xv[r]^2 for r in rows3])
        quads = [mSD[0] + CELLS[c][0] * mSD[1] + CELLS[c][1] * mSD[2] for c in others]
        data, facs = [], []
        for q in quads:
            fa = q.factor()
            cst = fa.unit()
            od = []
            for g, e in fa:
                cst *= g.lc() ^ e
                gm = g / g.lc()
                if e % 2:
                    od.append(gm)
                    if gm not in facs:
                        facs.append(gm)
            data.append((cst, od))
        vecs = [vector(GF(2), [1 if g in od else 0 for g in facs]) for _, od in data]
        kappas = []
        for bits in itertools.product([0, 1], repeat=4):
            if sum(bits) and sum((vecs[k] for k in range(4) if bits[k]), vector(GF(2), len(facs))) == 0:
                kappas.append(prod(data[k][0] for k in range(4) if bits[k]))
        r = matrix(GF(2), vecs).rank() if facs else 0
        B = sum(g.degree() for g in facs)
        genus = 1 + 2^(r - 2) * (B - 4) if r >= 1 else 0
        ram_K = [] if K is QQ else sorted(ZZ(K.discriminant()).prime_factors())
        odd_val = set()
        for kap in kappas:
            if K is QQ:
                fac = [(p, e) for p, e in QQ(kap).factor()] if QQ(kap) != 1 and QQ(kap) != -1 else []
                odd_val |= {int(p) for p, e in fac if e % 2}
            else:
                for pr, e in K.ideal(kap).factor():
                    if e % 2:
                        odd_val.add(int(pr.smallest_integer()))
        degc = 2^r
        res.append({'five_set': [CELLS[c] for c in P], 'orbit_size': int(K.degree()), 'r': int(r),
                    'B': int(B), 'genus': int(genus), 'component_degree': int(degc),
                    'Y2_if_smooth': int(2 * genus - 2 - 3 * degc),
                    'primes_ramified_in_line_field': [int(p) for p in ram_K],
                    'odd_primes_with_odd_kappa_valuation': sorted(p for p in odd_val if p != 2)})
    return res


fives = list(itertools.combinations(range(9), 5))
with open(OUT, 'a') as fh:
    for k, P in enumerate(fives):
        if k % NB != BATCH or (ONLY is not None and k not in ONLY):
            continue
        for rec in process(P):
            rec['five_set_index'] = k
            rec['seed'] = SEED
            fh.write(json.dumps(rec, default=int) + '\n')
            fh.flush()
        print('done five-set', k, flush=True)
