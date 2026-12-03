# Consistency check: Frobenius at p maps delta_C to (c/p) delta_C (C+- are defined
# over Q(sqrt c)), so the characteristic polynomial of Frobenius on H^2(Ytilde_T)^-
# must be divisible by prod_i (x - (c_i/p) p) over the certified basis of split classes.
import json, os, sys
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
lat = json.load(open(os.path.join(HERE, 'split_lattice.json')))
cp = json.load(open(os.path.join(HERE, 'charpolys.json')))
R.<x> = QQ[]
bad = 0; checked = 0
for lab, rec in lat.items():
    basis = rec.get('basis', [])
    if not basis:
        continue
    cs = [rec['sqrt_fields'][i] for i in basis]
    for p, cands in cp[lab]['primes'].items():
        p = int(p)
        if len(cands) != 1:
            continue
        P = R(cands[0]['charpoly'])
        Q = prod(x - kronecker_symbol(c, p) * p for c in cs)
        checked += 1
        if P % Q != 0:
            bad += 1
            print('FAIL', lab, p, P.factor(), cs)
print('checked', checked, 'failures', bad)
