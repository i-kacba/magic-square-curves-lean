"""Frobenius traces on the anti-invariant cohomology of the eight-line double planes
Oct_A: w^2 = prod_{c in A} l_c, |A| = 8 (configurations 8a, 8b, 8c).

As in Lemma K1 (the branch curve has only A1 and D4 points, all exceptional curves are defined
over F_p): tr(Frob_q | H^2(Oct~)^-) = sum_{P in P^2(F_q)} chi_q(f_A(P)), p >= 5.
d = dim H^2(Oct~)^- = 15 - t3(A) = 9, 10, 11.

Usage: python octic_frobenius.py P K   -> traces for k = 1..K appended to octic_traces.json.
Reuses the F_q machinery of frobenius.py.
"""
import json
import os
import sys

from frobenius import traces
from grid import HERE, load_configurations

OUT = os.path.join(HERE, 'octic_traces.json')


def main():
    p = int(sys.argv[1])
    K = int(sys.argv[2])
    conf = load_configurations()
    sets = {n: tuple(sorted(conf[n])) for n in ('8a', '8b', '8c')}
    data = {}
    if os.path.exists(OUT):
        with open(OUT) as fh:
            data = json.load(fh)
    for k in range(1, K + 1):
        key = f"{p}^{k}"
        if key in data:
            continue
        r = traces(p, k, sets)
        data[key] = r
        print(key, r, flush=True)
        with open(OUT, 'w') as fh:
            json.dump(data, fh, indent=1, sort_keys=True)


if __name__ == '__main__':
    main()
