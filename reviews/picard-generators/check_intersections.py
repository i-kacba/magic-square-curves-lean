"""Check intersections in the sign cover directly from local models."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt, prod
import sympy as sp

from check_lattices import RADICANDS, load, TYPES


CELLS = list(product((-1,0,1), repeat=2))
VECTORS = [(1,i,j) for i,j in CELLS]
m, S, D = VARS = sp.symbols('m S D')


def cross(u, v):
    return tuple(u[(i+1)%3]*v[(i+2)%3] - u[(i+2)%3]*v[(i+1)%3] for i in range(3))


def normalize(p):
    scale = gcd(*p) * (1 if next(x for x in p if x) > 0 else -1)
    return tuple(x//scale for x in p)


def evaluate(polynomial, point):
    return polynomial.eval(dict(zip(VARS, point)))


def support(points, p):
    return tuple(a for a in points if sum(c*x for c,x in zip(VECTORS[a],p)) == 0)


def labelled_group(cells, relations):
    def mask(items):
        return sum(1 << x for x in items)
    basis = []
    basis_ids = []
    span = {0}
    for ids in relations:
        t = mask(ids)
        if t not in span:
            basis.append(t)
            basis_ids.append(ids)
            span |= {t ^ x for x in span}
    assert len(span) == len(relations)
    # e_a acts on the component labels by evaluating the basis characters at e_a.
    flips = {a:sum(1 << j for j,t in enumerate(basis) if t & (1 << a)) for a in cells}
    return flips, basis_ids


def local_data(poly, active, crossings):
    """Known crossing points and the contacts of a smooth plane line or conic."""
    degree = poly.total_degree()
    info = {}
    grad = [poly.diff(x) for x in VARS]
    tangencies = set()
    if degree == 2:
        for index in active:
            _, i,j = VECTORS[index]
            restrict = sp.Poly(poly.as_expr().subs(m,-i*S-j*D), S,D)
            a,b,c = (restrict.coeff_monomial(mon) for mon in (S*S,S*D,D*D))
            if b*b == 4*a*c:
                tangencies.add(index)
    for p, branch in crossings.items():
        if evaluate(poly,p) != 0:
            continue
        vector = tuple(evaluate(part,p) for part in grad)
        orders = {a:2 if not any(cross(vector,VECTORS[a])) else 1 for a in branch}
        info[p] = orders
        for a,order in orders.items():
            if order == 2:
                tangencies.remove(a)
    unused = {a:degree - sum(data.get(a,0) for data in info.values()) for a in active}
    assert all(v >= 0 for v in unused.values())
    assert all(unused[a] == 2 for a in tangencies)
    odd_sets = [{a} for a,v in unused.items() if a not in tangencies for _ in range(v)]
    odd_sets.extend({a for a,e in orders.items() if e%2} for orders in info.values())
    return info, tangencies, [p for p in odd_sets if p]


def check_self(rows, ids, poly, active, curves, crossings):
    n = len(ids)
    flips, basis_ids = labelled_group(active, curves['W'])
    data, tangencies, odd = local_data(poly, active, crossings)
    W = {subset for k in range(0,len(active)+1,2) for subset in combinations(active,k)
         if all(len(p.intersection(subset))%2 == 0 for p in odd)}
    assert W == set(map(tuple,curves['W']))
    # For one component, the normalisation has degree 64/n and inertia 2 exactly at the odd places.
    kdeg = 32*poly.total_degree()//n
    twice_genus_minus_two = (64//n)*(len(odd)-4)//2
    delta = Counter()
    off = Counter()
    for orders in data.values():
        if len(orders) == 3:
            assert set(orders.values()) == {1}, 'tangencies at triple points should have been dropped'
        if len(orders) == 2:
            change = next(iter(orders)) if all(k==1 for k in orders.values()) else next(a for a,k in orders.items() if k==2)
            contribution = (2 if 2 in orders.values() else 1)*16
            target = off if flips[change] else delta
            target[flips[change]] += contribution
    for a in tangencies:
        # Simple branch with order-2 contact gives two transverse branches in w^2=u.
        target = off if flips[a] else delta
        target[flips[a]] += 32
    assert (2*delta[0]) % n == 0 and all((2*k)%n==0 for k in off.values())
    diag = twice_genus_minus_two + 2*delta[0]//n - kdeg
    assert all(rows[ids[i]][ids[j]] == (diag if i==j else 2*off[i^j]//n)
               for i in range(n) for j in range(n)), (str(poly.as_expr()), diag, rows[ids[0]][ids[0]], off)
    return flips, data, basis_ids


def node_checks(rows, ids, nodes, data, even_sets):
    count = 0
    for node_index, node in enumerate(nodes):
        triple = set(node['triple'])
        wanted = any(set(orders) == triple for orders in data.values())
        vals = [rows[node_index][j] for j in ids]
        if not wanted:
            assert not any(vals)
            continue
        # The four directions on the exceptional conic are a torsor under the
        # three local signs modulo their simultaneous flip. Restrict W to them.
        w0 = sum(triple.isdisjoint(t) for t in even_sets)
        assert Counter(vals) == Counter([4*w0//len(ids)]*(len(ids)//w0) + [0]*(len(ids)-len(ids)//w0))
        count += 1
    return count


def expected_line_pair(active, on, first_flips, second_flips):
    if len(on) == 3:
        # Blowing up the plane separates the two distinct directions.
        return Counter()
    # Enumerate one representative per point of the fibre. Projective sign
    # changes are anchored at a coordinate nonzero there.
    free = sorted(set(active)-set(on))[1:]
    labels = [(0,0)]
    for a in free:
        labels += [(u^first_flips[a],v^second_flips[a]) for u,v in labels]
    if len(on) == 2:
        branches = [(0,0),(first_flips[on[0]],0),(0,second_flips[on[0]]),
                    (first_flips[on[0]],second_flips[on[0]])]
    else:
        branches = [(0,0)]
    factor = 2 if len(on) == 1 else 1
    blocks = Counter()
    for i,j in labels:
        for u,v in branches:
            blocks[i^u,j^v] += factor
    return Counter(blocks.values())


def square_class(value):
    value = int(value)
    assert value
    hits = [r for r in RADICANDS if value*r > 0 and isqrt(value*r)**2 == value*r]
    assert len(hits) == 1, value
    return hits[0]


def cell_value(a, point):
    return sum(c*x for c,x in zip(VECTORS[a],point))


def curve_sample(poly, active):
    if poly.total_degree() == 1:
        coeffs = tuple(poly.coeff_monomial(x) for x in VARS)
        lin = sp.Matrix([coeffs]).nullspace()
        candidates = [list(lin[0]+t*lin[1]) for t in range(10)]
    else:
        all_crossings = {normalize(cross(a,b)) for a,b in combinations(VECTORS,2)}
        P = sp.Matrix(next(p for p in sorted(all_crossings) if not evaluate(poly,p)))
        candidates = []
        for t in range(1,20):
            Q = sp.Matrix((1,t,t*t))
            FQ = evaluate(poly,Q)
            linear = evaluate(poly,P+Q)-FQ
            candidates.append(list(FQ*P-linear*Q))
    point = next(x for x in candidates if all(cell_value(a,x) for a in active))
    den = sp.ilcm(1,*(v.q for v in point))
    point = [int(x*den) for x in point]
    assert evaluate(poly,point)==0
    return point


def check(name):
    config = load('xa_'+name)
    rows, gens = load('xa_'+name+'_gram'), load('xa_'+name+'_gens')
    nodes = [g for g in gens if g['kind']=='node']
    assert all(rows[i][j] == (-2 if i==j else 0) for i in range(len(nodes)) for j in range(len(nodes)))
    active = config['cells']
    crossings = {}
    for a,b in combinations(active,2):
        p = normalize(cross(VECTORS[a],VECTORS[b]))
        crossings[p] = support(active,p)
    for node in nodes:
        triple = tuple(node['triple'])
        p = next(p for p,t in crossings.items() if t==triple)
        assert all(square_class(cell_value(int(d),p))==c for d,c in node['sqf_l'].items())
    ids_by_curve = defaultdict(list)
    for index,g in enumerate(gens):
        if g['kind']=='comp':
            assert g['mask'] == len(ids_by_curve[g['curve']])
            ids_by_curve[g['curve']].append(index)
    lines = []
    node_count = 0
    conics = 0
    for index,ids in ids_by_curve.items():
        record = config['curves'][index]
        assert not record['dropped'] and record['n_components'] == len(ids)
        eq = sp.sympify(record['eq'].replace('^','**'), locals=dict(zip(('m','S','D'), VARS)))
        poly = sp.Poly(eq, *VARS, domain=sp.QQ)
        flips, local, basis_ids = check_self(rows,ids,poly,active,record,crossings)
        if basis_ids:
            sample = curve_sample(poly,active)
            scales = [square_class(prod(cell_value(a,sample) for a in t)) for t in basis_ids]
            assert all(scales==gens[j]['basis_c'] for j in ids)
        node_count += node_checks(rows,ids,nodes,local,record['W'])
        if poly.total_degree()==1:
            coeffs = tuple(int(c*sp.ilcm(1, *(a.q for a in poly.coeffs()))) for c in (poly.coeff_monomial(x) for x in VARS))
            lines.append((coeffs,ids,flips))
        else:
            assert poly.total_degree()==2
            conics += 1
    count = Counter()
    for (a,ids,fa),(b,jds,fb) in combinations(lines,2):
        on = support(active,normalize(cross(a,b)))
        expected = expected_line_pair(active,on,fa,fb)
        actual = Counter(rows[i][j] for i in ids for j in jds if rows[i][j])
        assert actual == expected, (name,a,b,on,actual,expected)
        count[len(on)] += 1
    print(name, 'same-curve blocks', len(lines), '+', conics, 'node incidences', node_count,
          'distinct line blocks by number of branches', sorted(count.items()), flush=True)


if __name__ == '__main__':
    for name in TYPES:
        check(name)
