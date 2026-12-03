"""Count and reconstruct the normalized Frobenius polynomials of the eight-line double planes."""

import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

from sympy import Poly, QQ, Symbol


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from elliptic import DIMENSIONS, elliptic_traces

ROOT = HERE.parents[1]
DEGREE = (9, 10, 11)
t = Symbol('t')


def field_table_module():
    path = ROOT / 'surfaces/picard/frobenius.py'
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location('six_line_finite_fields', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def characteristic_candidates(p, traces, dimension):
    powers = [QQ(trace, p**r) for r, trace in enumerate(traces, 1)]
    coeffs = [QQ(1)]
    for j in range(1, len(powers) + 1):
        coeffs.append(-sum(coeffs[j-r] * powers[r-1] for r in range(1, j + 1)) / j)
    for sign in (-1, 1):
        full = dict(enumerate(coeffs))
        for j, value in enumerate(coeffs):
            if full.setdefault(dimension-j, sign*value) != sign*value:
                break
        else:
            if len(full) == dimension+1:
                yield Poly(sum(x*t**(dimension-j) for j, x in full.items()), t, domain=QQ)


def report(prime, rows):
    for name, dimension, traces in zip(('8a', '8b', '8c'), DEGREE, zip(*rows)):
        for f in characteristic_candidates(prime, traces, dimension):
            factors = f.factor_list()[1]
            cyclotomic = [(g, e) for g, e in factors if g.is_cyclotomic]
            rank_bound = dimension - sum(g.degree()*e for g, e in cyclotomic)
            print(prime, name, 'noncyclotomic degree', rank_bound,
                  ' * '.join(f'({g.as_expr()})^{e}' for g, e in factors), flush=True)


def main():
    import numpy as np

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('data', type=Path)
    parser.add_argument('ranges', nargs='+', help='p:r, counting powers up to p^r')
    parser.add_argument('--skip-elliptic', action='store_true')
    opts = parser.parse_args()
    field = field_table_module()
    data = json.loads(opts.data.read_text()) if opts.data.exists() else {}
    for pair in opts.ranges:
        p, limit = map(int, pair.split(':'))
        row = data.setdefault(str(p), [])
        for r in range(len(row)+1, limit+1):
            _, parity = field.field_tables(p, r)
            chi = np.where(parity < 0, 0, 1 - 2*parity).astype(np.int8)
            answer = subprocess.check_output(
                [str(opts.binary.resolve()), str(p), str(r)], input=chi.tobytes()
            )
            row.append(list(map(int, answer.split())))
            print(p, r, row[-1], flush=True)
            opts.data.write_text(json.dumps(data, indent=2) + '\n')
        report(p, row)
        if p >= 7 and not opts.skip_elliptic and limit >= 3:
            elliptic_file = opts.data.with_name('elliptic_traces.json')
            ell_data = json.loads(elliptic_file.read_text()) if elliptic_file.exists() else {}
            traces = ell_data.setdefault(str(p), [])
            for r in range(len(traces)+1, 4):
                traces.append(elliptic_traces(field, p, r))
                elliptic_file.write_text(json.dumps(ell_data, indent=2) + '\n')
            for name, dimension in DIMENSIONS.items():
                values = [entry[name] for entry in traces]
                for f in characteristic_candidates(p, values, dimension):
                    print(p, name, values, f.factor_list()[1], flush=True)


if __name__ == '__main__':
    main()
