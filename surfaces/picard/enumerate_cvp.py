"""Classes of geometric genus <= 1 type over Q, by K-degree (REPORT.md, "State for resumption").

Lattice: L^Gal, the Galois-fixed part of the curve lattice (inv_<NAME>.json: gram, K, curves).  A geometrically integral curve D over Q of K-degree d and geometric genus
<= 1 that is not a known curve satisfies
    -2 - d <= D^2 <= d^2/16 (Hodge index),  D^2 = d mod 2,  D.E >= 0 for every known orbit E;
negative curves (D^2 <= -1) are the band of reviews/ns-field/REPORT.md (defect 1).  For each d we write
D = x0 + Z w with K.x0 = d and Z a basis of K-perp, so that -D^2 <= 2 + d becomes a closest-vector
condition |w - t|_Q^2 <= R for the positive form Q = -Z^T G Z, enumerated by PARI's qfcvp with a margin;
every candidate is then checked exactly.

Usage: python enumerate_cvp.py NAME DMAX   (needs gp in PATH or $GP)  -> cvp_<NAME>.txt, cvp_<NAME>.json
"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    name, dmax = sys.argv[1], int(sys.argv[2])
    inv = json.load(open(os.path.join(HERE, f'inv_{name}.json')))
    G = [[int(x) for x in r] for r in inv['gram']]
    k = [int(x) for x in inv['K']]
    orbits = inv['curves']
    E = [[int(x) for x in o['coords']] for o in orbits]
    gp = ['default(parisizemax, "2G");']
    gp.append('G = Mat([' + ';'.join(','.join(map(str, r)) for r in G) + ']);')
    gp.append('k = [' + ','.join(map(str, k)) + ']~;')
    gp.append('E = Mat([' + ';'.join(','.join(map(str, e)) for e in E) + ']);')
    gp.append(f'DMAX = {dmax};')
    gp.append(r'''
Gk = G*k; n = #G;
[H, U] = mathnf(Mat(Gk~), 1);
u = U[, n]; g = (Gk~*u);
if (g < 0, u = -u; g = -g);
Z = matkerint(Mat(Gk~));
Q = -Z~*G*Z;
EG = E*G;
res = List();
for (d = 1, DMAX,
  if (d % g, next);
  x0 = (d/g)*u;
  b = Z~*G*x0;
  t = matsolve(Q, b);
  R = 2 + d + x0~*G*x0 + t~*Q*t;
  if (R < 0, print("d = ", d, ": empty"); next);
  V = qfcvp(Q, t, R + 1/100)[3];
  cnt = 0; neg = 0; nonneg = 0; surv = List();
  for (i = 1, #V,
    w = V[, i]; x = x0 + Z*w; s = x~*G*x;
    if (s < -2-d || (s - d) % 2 || 16*s > d^2, next);
    cnt++;
    if (s <= -1, neg++, nonneg++);
    ww = EG*x; bad = 0; self = 0;
    for (j = 1, #ww, if (ww[j] < 0, if (E[j,]~ == x, self = j, bad = 1)));
    if (!bad, listput(surv, [d, s, self, x~])));
  print("d = ", d, ": enumerated ", #V, ", in the band ", cnt, " (negative ", neg, ", D^2 >= 0 ", nonneg, "), surviving ", #surv);
  for (i = 1, #surv, listput(res, surv[i])));
print("SURVIVORS");
for (i = 1, #res, my(r = res[i]); print(r[1], " ", r[2], " ", r[3], " ", r[4]));
quit;
''')
    with tempfile.NamedTemporaryFile('w', suffix='.gp') as f:
        f.write('\n'.join(gp) + '\n')
        f.flush()
        gpbin = os.environ.get('GP', 'gp')
        out = subprocess.run([gpbin, '-q', f.name], capture_output=True, text=True, stdin=subprocess.DEVNULL)
    txt = out.stdout + out.stderr
    open(os.path.join(HERE, f'cvp_{name}.txt'), 'w').write(txt)
    surv = []
    if 'SURVIVORS' in out.stdout:
        for line in out.stdout.split('SURVIVORS')[1].strip().splitlines():
            parts = line.split(' ', 3)
            if len(parts) < 4:
                continue
            d, s, self_ = int(parts[0]), int(parts[1]), int(parts[2])
            surv.append({'d': d, 'D2': s, 'known_orbit': (orbits[self_ - 1]['label'] if self_ else None)})
    json.dump({'name': name, 'dmax': dmax, 'survivors': surv}, open(os.path.join(HERE, f'cvp_{name}.json'), 'w'),
              indent=1)
    print(out.stdout.split('SURVIVORS')[0][-3000:], out.stderr[-1500:])
    from collections import Counter
    print(Counter((x['d'], x['D2'], x['known_orbit']) for x in surv))


if __name__ == '__main__':
    main()
