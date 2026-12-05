"""Replay of Theorem G1E: the squeeze on one rational line y = c1 x + c0 with own combinations C_j.

Usage: python3 certify_line.py c1 c0 [--primes=p,q] [--cseed=N] [--no-lower] [--no-upper] [--out=file.json]
Primes must be NTT primes listed in upper.PRIMES (2013265921, 469762049, 998244353).
"""
import json
import sys
import time

import localdata
import minors
import upper


def run(c1, c0, primes, cseed, do_lower=True, do_upper=True, AA=None, label=''):
    t0 = time.time()
    rows = minors.rows_on_line(c1, c0, AA)
    Cs = minors.my_C(seed=cseed)
    Ms = minors.minors(rows, Cs)
    UC = [minors.ucoeffs(M) for M in Ms]
    t1 = time.time()
    sp = minors.special_points(c1, c0)
    vals = [s for _, s in sp]
    assert len(set(vals)) == 12, 'line not in general position (special points coincide)'
    out = {'line': [c1, c0], 'cseed': cseed, 'label': label, 'time_minors': round(t1 - t0, 1)}
    if do_lower:
        lb = localdata.line_bounds(UC, c1, c0, sp)
        out['lower'] = lb
        out['lower_total'] = sum(min(v['pairs']['01']['lambda'], v['pairs']['02']['lambda']) for v in lb.values())
        out['time_lower'] = round(time.time() - t1, 1)
    out['upper'] = {}
    if do_upper:
        for p in primes:
            t2 = time.time()
            smod = []
            for name, s in sp:
                assert s.denominator % p
                smod.append((name, s.numerator * pow(s.denominator, -1, p) % p))
            assert len(set(v for _, v in smod)) == 12, 'special points collide mod p'
            Rs, nsyl = upper.resultants_modp(UC, p)
            rep = upper.gcd_report(Rs, smod, p)
            rep['sylvester_checks'] = nsyl
            rep['time'] = round(time.time() - t2, 1)
            out['upper'][str(p)] = rep
    return out


def show(out):
    print('line y = %d x + %d, C seed %d %s; minors %.1fs' % (out['line'][0], out['line'][1], out['cseed'],
                                                            out['label'], out['time_minors']))
    lb = out.get('lower')
    ups = out['upper']
    names = list(lb.keys()) if lb else list(next(iter(ups.values()))['points'].keys())
    hdr = '%-12s %-9s %-46s %7s %7s' % ('point', 'contents', 'centres: 2covol (01) [chain]', 'lam01', 'lam02')
    for p in ups:
        hdr += '  | mod %s: ord R01,R02,gcd' % p
    print(hdr)
    for n in names:
        line = '%-12s' % n
        if lb:
            v = lb[n]
            cen = '; '.join('%s:%s %s' % (c['centre'], c['two_covol'], c['chain']) for c in v['pairs']['01']['centres'])
            nl = v['pairs']['01']['nonlinear_gcd_factors'] + v['pairs']['02']['nonlinear_gcd_factors']
            if nl:
                cen += ' NONLINEAR %s' % nl
            line += ' %-9s %-46s %7d %7d' % (v['contents'], cen[:46], v['pairs']['01']['lambda'], v['pairs']['02']['lambda'])
        for p, rep in ups.items():
            line += '  | %s' % (rep['points'][n],)
        print(line)
    if lb:
        print('sum of min(lambda_01, lambda_02) = %d   (exact lower bounds, %.1fs)' % (out['lower_total'], out['time_lower']))
    for p, rep in ups.items():
        print('mod %d: deg R01 = %d, deg R02 = %d, affine gcd degree %d, z-power %d, D_p = %d, special affine total %d,'
              ' NON-SPECIAL gcd degree %d  (%d Sylvester checks, %.1fs)' % (
                  int(p), rep['deg_R01'], rep['deg_R02'], rep['deg_gcd_affine'], rep['z_power'], rep['D_p'],
                  rep['special_affine_total'], rep['nonspecial_degree'], rep['sylvester_checks'], rep['time']))
        if lb:
            verdict = 'CERTIFIED' if rep['D_p'] == out['lower_total'] else (
                'ERROR (lower > upper)' if out['lower_total'] > rep['D_p'] else 'NOT CERTIFIED (deficit %d)' % (rep['D_p'] - out['lower_total']))
            print('  squeeze mod %s: lower %d vs upper %d -> %s' % (p, out['lower_total'], rep['D_p'], verdict))


def main(argv):
    c1, c0 = int(argv[0]), int(argv[1])
    primes = [2013265921, 469762049]
    cseed = 8675309
    do_lower = do_upper = True
    outf = None
    for a in argv[2:]:
        if a.startswith('--primes='):
            primes = [int(v) for v in a.split('=')[1].split(',')]
        elif a.startswith('--cseed='):
            cseed = int(a.split('=')[1])
        elif a == '--no-lower':
            do_lower = False
        elif a == '--no-upper':
            do_upper = False
        elif a.startswith('--out='):
            outf = a.split('=')[1]
    out = run(c1, c0, primes, cseed, do_lower, do_upper)
    if outf:
        with open(outf, 'w') as fh:
            json.dump(out, fh, default=str)
    show(out)


if __name__ == '__main__':
    main(sys.argv[1:])
