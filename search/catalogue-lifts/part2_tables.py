"""Markdown tables for PART2.md from genus7.json, genus7_points.json, bremner_lines.json and
bremner_conics.json.  Plain Python: .venv/bin/python -B search/catalogue-lifts/part2_tables.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def fmt(s):
    return str(s).replace('**', '^').replace('*', '')


def main():
    g7 = json.load(open(os.path.join(HERE, 'genus7.json')))
    pts = {(r['curve'], r['mask']): r for r in json.load(open(os.path.join(HERE, 'genus7_points.json')))['lifts']}
    print('| Curve | Config | Cells (`X` = square) | Basis `c_i` (`c_0` = (1,0)) | Genus-one quotient | Jacobian: conductor, torsion, rank | `Q₂`-points | Rational parameters found (height in genus7_points.json) |')
    print('|---|---|---|---|---|---|---|---|')
    for r in g7:
        q1 = [q for q in r['quotients'] if q['genus'] == 1][0]
        p = pts[(r['curve'], r['mask'])]
        g = p['genus_one_quotient']
        print('| `%s` | `%s` | `%s` | %s | `y² = %s·(%s)` | %s, %s, %s | %s | %s |' % (
            r['curve'], r['config'], r['mask'], ', '.join('`%s`' % (tuple(b),) for b in r['basis']),
            q1['kappa'], fmt(q1['odd']), g['conductor'], g['torsion'], g['rank_bounds'][0],
            'none' if g['local'].get('2') is False or g['local'].get(2) is False else g['local'],
            ', '.join('x = %d/%d' % tuple(t) for t in [v for k, v in p.items()
                                                      if k.startswith('points_on_Y_height_le_')][0]) or 'none'))
    print()
    for r in g7[:1]:
        print('Example (`%s` on `%s`, `%s`):' % (r['curve'], r['config'], r['mask']))
        for e in r['equations']:
            print('    ' + fmt(e))
        for q in r['quotients']:
            print('    quotient genus %d: y^2 = %d*(%s)' % (q['genus'], q['kappa'], fmt(q['odd'])))


if __name__ == '__main__':
    main()
