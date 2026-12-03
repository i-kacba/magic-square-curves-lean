"""Merge conics.json (Theorem LS-plane), pencils.json (Theorem LS-P3) and the twisted-cubic result into curves.json:
one record per (orbit of curves under the covering group and the stabiliser of A, cell set A).
Run after planes.py, pencils.py and twisted_cubics.py:
  .venv/bin/python search/linear-sections/make_curves.py
"""
import json
import os

from ls_common import HERE


def obstruction(grp):
    gens = []
    span = {1}
    from ls_common import sqfree_class
    for g in sorted([x for x in grp if x != 1], key=abs):
        if g not in span:
            gens.append(g)
            span |= {sqfree_class(x * g) for x in span}
    return gens


def main():
    conics = json.load(open(os.path.join(HERE, 'conics.json')))
    pencils = json.load(open(os.path.join(HERE, 'pencils.json')))
    import glob
    tc = []
    for fn in sorted(glob.glob(os.path.join(HERE, 'twisted_cubics_galois_*.json'))):
        tc += json.load(open(fn))
    tc_configs = sorted({x['config'] for x in tc})
    keep = ['cells', 'config', 'board', 'kind', 'genus', 'degree_P6', 'span_dim', 'construction', 'plane_image',
            'plane_degree', 'map_degree', 'components_in_orbit', 'field_of_definition', 'square_class_group',
            'degenerate', 'degeneracy', 'rational_points', 'zero_classes', 'vanishing_cells',
            'proportionality_constants', 'tangent_cells', 'transversal_cells', 'tangency_constants', 'conic_param',
            'equations', 'model_over_Q', 'l_d_on_conic', 'transversal_forms_on_conic', 'B', 'r', 'jacobian']
    recs = []
    for src, rs in (('planes.py', conics['records']), ('pencils.py', pencils['records'])):
        for r in rs:
            out = {k: r[k] for k in keep if k in r}
            out['source'] = src
            out['obstructing_square_classes'] = obstruction(r.get('square_class_group', [1]))
            if 'rational_points' not in out:
                if out['field_of_definition'] != 'Q':
                    out['rational_points'] = ('no component is defined over Q; rational points of X_A on these '
                                              'curves lie over the finitely many points where the components meet')
            out['galois_stable_member'] = (out['field_of_definition'] == 'Q')
            recs.append(out)
    for i, r in enumerate(recs):
        r['id'] = 'LS-%s-%03d' % (r['config'], i)
    out = {
        'description': 'Curves on X_A (seven, eight and nine cells) characterised by their linear span: all conics '
                       '(span P^2, Theorem LS-plane), all curves of degree 4 spanning a P^3 (Theorem LS-P3), and twisted '
                       'cubics (none; section 4). One record per orbit under the covering group and the '
                       'stabiliser of the cell set; components_in_orbit counts the covering-group orbit. '
                       'Cell sets are the representatives of surfaces/invariants/configurations.json.',
        'completeness': {
            'conics': 'complete over Q-bar for every configuration (Theorem LS-plane; written proof, unrefereed; '
                      'independent Groebner check for all 253 charts of the seven-cell configurations)',
            'degree_4_in_P3': 'complete over Q-bar (Theorem LS-P3; written proof, unrefereed)',
            'twisted_cubics': ('none on any seven-, eight- or nine-cell surface (Lemmas T1-T3, written proof, '
                               'unrefereed, plus exact Groebner computation over Q for all Galois orbits of '
                               'systems)' if len(tc_configs) == 8 and all(x['dim'] == -1 for x in tc)
                               else 'see REPORT.md section 4'),
            'P4': 'net case (s = 3) reduced to plane conics tangent to four cell lines (Proposition LS-P4); '
                  'the case s = 4 (rational normal quartics, elliptic quintics) is open here',
        },
        'records': recs,
    }
    with open(os.path.join(HERE, 'curves.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    print(len(recs), 'records')


if __name__ == '__main__':
    main()
