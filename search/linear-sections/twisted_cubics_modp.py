"""Fast modular census of the twisted-cubic systems of twisted_cubics.py.

The systems are defined over Q(zeta_8). For a prime p = 1 mod 8 every prime of Q(zeta_8) above p has
residue field F_p; we map zeta_8 to an element z of F_p with z^4 = -1 and let Singular compute dim and
vdim over F_p-bar. This is a census (it locates the systems with solutions and counts them for a good
prime); the exact statements rest on twisted_cubics.py (exact Groebner bases over Q(zeta_8)) and on
tc_solve.sage (exact solutions and independent verification).
Run:  .venv/bin/python search/linear-sections/twisted_cubics_modp.py [p] [config ...]
"""
import json
import os
import subprocess
import sys
import tempfile

import sympy as sp

import twisted_cubics as tc
from ls_common import HERE

SINGULAR = os.environ.get('SINGULAR', 'Singular')


def zeta8(p):
    g = sp.primitive_root(p)
    return pow(g, (p - 1) // 8, p)


def to_modp(ex, p, z, varlist):
    ex = sp.expand(ex.subs(tc.al, z))
    P = sp.Poly(ex, *varlist)
    terms = []
    for mon, cf in P.terms():
        cf = sp.Rational(cf)
        v = (cf.p * pow(cf.q, -1, p)) % p
        if v == 0:
            continue
        mstr = '*'.join('%s^%d' % (varlist[i], e) for i, e in enumerate(mon) if e)
        terms.append('%d%s' % (v, ('*' + mstr) if mstr else ''))
    return '+'.join(terms) if terms else '0'


def main():
    args = sys.argv[1:]
    p = int(args[0]) if args and args[0].isdigit() else 40961
    names = [x for x in args if not x.isdigit()] or [n for n in sorted(tc.CONFIGS) if len(tc.CONFIGS[n]) == 7]
    assert sp.isprime(p) and p % 8 == 1
    z = zeta8(p)
    res = []
    for name in names:
        A = tc.CONFIGS[name]
        for meta, eqs, varlist, q in tc.systems(A):
            polys = [to_modp(e, p, z, varlist) for e in eqs]
            script = 'ring R = %d, (%s), dp;\nideal I = %s;\nideal J = std(I);\nint d = dim(J);\nprint(d);\n' \
                     'if (d == 0) { print(vdim(J)); ideal Rd = std(radical(J)); print(vdim(Rd)); }\nquit;\n' % (
                         p, ','.join(str(v) for v in varlist), ',\n'.join(polys))
            script = 'LIB "primdec.lib";\n' + script
            with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False) as fh:
                fh.write(script)
                fn = fh.name
            try:
                r = subprocess.run([SINGULAR, '-q', fn], capture_output=True, text=True, timeout=1200)
            finally:
                os.unlink(fn)
            vals = [int(x) for x in r.stdout.split()[:3]]
            meta.update({'config': name, 'p': p, 'dim': vals[0], 'vdim': vals[1] if len(vals) > 1 else None,
                         'points': vals[2] if len(vals) > 2 else None})
            res.append(meta)
            print(name, meta['chart'], meta['h_prime_root'], meta['s_order'], 'dim', vals, flush=True)
    with open(os.path.join(HERE, 'twisted_cubics_modp_%d.json' % p), 'w') as fh:
        json.dump(res, fh, indent=1)


if __name__ == '__main__':
    main()
