"""Picard numbers of the minimal resolutions of X_A (k = 7) and bounds for k = 8, 9,
from the eigenspace decomposition (eigenspaces.json) and the six-line K3 ranks
(proved in REPORT.md, Theorem K2).

  rho(X_A) = b2 - sum_{|T|=6} (22 - rho(K3_T)) - sum_{|T|=8} t(Oct_T),
  6 <= t(Oct_T) <= dim of the |T| = 8 piece  (p_g = 3 on each eight-line piece).

Run:  python picard_numbers.py   (< 1 s).  Writes picard_numbers.json.
"""
import json
import os

from grid import HERE, bremner_label, load_configurations

RHO_K3 = {  # Theorem K2 (Bremner labels)
    'I': 19, 'II': 20, 'III': 20, 'IV': 20, 'V': 20, 'VI': 20, 'VII': 19, 'VIII': 18,
    'IX': 18, 'X': 19, 'XI': 19, 'XII': 19, 'XIII': 20, 'XIV': 19, 'XV': 18, 'XVI': 19}


def main():
    names6 = {bremner_label(A): n for n, A in load_configurations().items() if len(A) == 6}
    eig = json.load(open(os.path.join(HERE, 'eigenspaces.json')))
    out = {}
    for name, rec in sorted(eig.items()):
        b2 = rec['b2']
        six = rec['eigenspaces'].get('|T|=6', [])
        eight = rec['eigenspaces'].get('|T|=8', [])
        t6 = sum(22 - RHO_K3[r['K3_label']] for r in six)
        lo_oct = sum(6 for _ in eight)
        hi_oct = sum(r['dim'] for r in eight)
        comp = sorted(names6[r['K3_label']] for r in six)
        if eight:
            rho = (b2 - t6 - hi_oct, b2 - t6 - lo_oct)
        else:
            rho = (b2 - t6, b2 - t6)
        out[name] = {'b2': b2, 'h11': rec['h11'], 'six_line_pieces': comp,
                     'transcendental_from_K3_pieces': t6, 'rho_interval': list(rho)}
        print(f"{name}: b2={b2} h11={rec['h11']} K3 pieces {' '.join(comp)}; "
              f"sum(22-rho)={t6}; rho in [{rho[0]}, {rho[1]}]")
    with open(os.path.join(HERE, 'picard_numbers.json'), 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
