"""Table of the fibre components of genus <= 1 of the quadric fibrations (PART3.md, section 1).

Reads exotic/second/data/fibres.json (fibres.sage). For each seven-square surface and each distinct plane
curve (line or conic) carrying fibre components of geometric genus <= 1, it lists:
 * genus of the components and the number of components in one fibre: 2^(r_gen - r), with r_gen = 4
   for the pencils through a kept triple point (rank 3) and r_gen = 3 for the tangential pencils (rank 4);
   a value > 1 means a reducible fibre whose components all have that genus;
 * whether the components are defined over K_A, over Q, and the relation classes;
 * the local filter of Theorem L (curves over Q);
 * whether the curve passes through P_0 = (1 : 0 : 0) with a rational place (for a line or a smooth
   conic over Q, passing through P_0 is the same as having a rational place there).

Run from the repository root: .venv/bin/python exotic/second/scripts/fibres_table.py
Output: exotic/second/data/fibres_table.json; the per-surface Markdown tables of PART3.md section 1 on stdout.
"""
import json
import os

import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
m, S, D = sp.symbols('m S D')
fib = json.load(open(os.path.join(ROOT, 'exotic', 'second', 'data', 'fibres.json')))['records']
out, summary = {}, {}
for name, recs in sorted(fib.items()):
    rows = {}
    for r in recs:
        if not isinstance(r.get('genus'), int) or r['genus'] > 1:
            continue
        rgen = 4 if r['fibration'] == 'rank3' else 3
        if r['field'] == 'Q':
            F = sp.expand(sp.sympify(r['curve'], locals={'m': m, 'S': S, 'D': D}))
            through_P0 = sp.expand(F.subs({m: 1, S: 0, D: 0})) == 0
            key = str(sp.factor(F))
        else:
            # quadratic-field conic: matrix entries listed row-major; P_0 on it iff M[0][0] = 0
            mat = r['curve'].split('matrix ')[1]
            through_P0 = mat.strip('[]').split(',')[0].strip(" '") == '0'
            key = r['curve']
        kind = 'line' if r['type'].startswith('line') else 'conic'
        if kind == 'conic':
            per_fibre = 2 ** (rgen - r['r'])
        elif r['fibration'] == 'rank3':
            per_fibre = 2 ** (rgen - r['r'])
        else:
            per_fibre = None          # support of a degenerate (double-line) fibre
        row = rows.setdefault(key, {
            'curve': key, 'kind': kind, 'field': r['field'], 'genus': r['genus'], 'r': r['r'], 'B': r['B'],
            'components_of_lift': r['components'], 'degenerate': r.get('degenerate', False),
            'components_over_K_A': r['components_over_K_A'], 'components_over_Q': r['components_over_Q'],
            'kappa_classes': sorted({k for _, k in r['kappa']}, key=str),
            'filter_L': r.get('filter_L'), 'through_P0_rational_place': bool(through_P0) and r['field'] == 'Q',
            'fibrations': [], 'components_per_fibre': set()})
        row['fibrations'].append(r['fibration'] + ':' + str(r.get('triple') or r.get('T')))
        if per_fibre is not None:
            row['components_per_fibre'].add(per_fibre)
    for row in rows.values():
        row['components_per_fibre'] = sorted(row['components_per_fibre'])
        row['fibrations'] = len(row['fibrations'])
    out[name] = list(rows.values())
    nondeg = [x for x in rows.values() if not x['degenerate']]
    summary[name] = {
        'distinct curves': len(rows),
        'non-degenerate': len(nondeg),
        'of which genus 0': sum(1 for x in nondeg if x['genus'] == 0),
        'reducible fibres (components per fibre > 1)': sum(1 for x in rows.values() if any(k > 1 for k in x['components_per_fibre'])),
        'components outside K_A': sum(1 for x in rows.values() if not x['components_over_K_A']),
        'non-degenerate with components over Q': sum(1 for x in nondeg if x['components_over_Q']),
        'non-degenerate passing 24 | F(1,0,0)': sum(1 for x in nondeg if x['filter_L'] and x['filter_L']['24_divides_F(1,0,0)']),
        'non-degenerate passing the Z_2 ball': sum(1 for x in nondeg if x['filter_L'] and x['filter_L']['Z2_ball']),
        'through P_0 with a rational place': sum(1 for x in rows.values() if x['through_P0_rational_place']),
        'through P_0, non-degenerate': sum(1 for x in nondeg if x['through_P0_rational_place']),
    }
    print(name, summary[name])
json.dump({'summary': summary, 'curves': out},
          open(os.path.join(ROOT, 'exotic', 'second', 'data', 'fibres_table.json'), 'w'), indent=1, default=str)


def sqf(n):
    s_ = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s_ *= p
    return s_


def field_name(base, kappas):
    """Field of the lift components: the plane field with sqrt(kappa) adjoined (Proposition C2)."""
    if base != 'Q':
        return base.replace('sqrt ', '√') + '(√κ) ⊂ K_A'
    span, gens = {1}, []
    for k in sorted({sqf(int(x)) for x in kappas}, key=lambda x: (abs(x), x < 0)):
        if k not in span:
            gens.append(k)
            span |= {sqf(k * x) for x in span}
    return 'Q' if not gens else 'Q(' + ', '.join('i' if g == -1 else f'√{g}' for g in gens) + ')'


for name, rows in sorted(out.items()):
    print(f'\n#### `{name}`\n')
    print('| plane curve | g | r | B | per fibre | component field | 24 \\| F(1,0,0) · Z₂ · Z₃ | rational place over P₀ |')
    print('|---|---|---|---|---|---|---|---|')
    for x in sorted(rows, key=lambda x: (x['degenerate'], x['kind'], x['field'] != 'Q', x['genus'], x['curve'])):
        curve = x['curve'] if x['field'] == 'Q' else x['curve'].split(':')[0].replace('sqrt ', '√')
        curve = f'`{curve} = 0`' if x['field'] == 'Q' else curve
        if x['degenerate']:
            curve += ' (deg.)'
        per = ', '.join(map(str, x['components_per_fibre'])) or 'double line'
        f = x['filter_L']
        filt = '—' if f is None else ' · '.join('✓' if f[k] else '✗' for k in ('24_divides_F(1,0,0)', 'Z2_ball', 'Z3_ball'))
        print(f"| {curve} | {x['genus']} | {x['r']} | {x['B']} | {per} | {field_name(x['field'], x['kappa_classes'])} "
              f"| {filt} | {'yes' if x['through_P0_rational_place'] else 'no'} |")
