"""Exact generic-divisor tests in ramified charts. Requires python-flint."""
import json
from itertools import combinations, product
from pathlib import Path

from flint import fmpz_mpoly_ctx, fmpz_mat

DATA = Path(__file__).resolve().parents[2] / "nine/genus-one/data"
SOURCE = fmpz_mpoly_ctx.get(("m", "a", "b", "u", "p", "q"))
CHART = fmpz_mpoly_ctx.get(("t", "s", "v"))
CELLS = list(product((-1, 0, 1), repeat=2))


def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]


def polynomial(records):
    return SOURCE.from_dict({tuple(a+b): int(c) for a, b, c in records})


def evaluate(poly, x, dx):
    return poly.compose(*(CHART.constant(q) if isinstance(q, int) else q
                          for q in x + cross(x, dx)), ctx=CHART)


def order(poly):
    assert poly
    return min(alpha[0] for alpha in poly.monoms())


def node_charts(poly, m, char):
    t,s,v = CHART.gens()
    line = [(1,i,j) for i,j in CELLS]
    points = set()
    for u,w in combinations(line, 2):
        point = cross(u,w)
        g = [c for c in CELLS if point[0]+c[0]*point[1]+c[1]*point[2] == 0]
        if len(g) != 3:
            continue
        pivot = next(i for i in range(3) if point[i])
        point = tuple(a//point[pivot] for a in point)
        if point in points:
            continue
        points.add(point)
        i, j = [k for k in range(3) if k != pivot]
        x, dx = list(point), [0,0,0]
        x[i], x[j] = x[i]+t**2, x[j]+s*t**2
        dx[i], dx[j] = 2*t*v, 2*s*t*v+t**2
        e = sum((m+int(c in char))//2 for c in g)
        yield point, len(char.intersection(g))-2*e, evaluate(poly, x, dx)
    assert len(points) == 8


def chart_orders(poly, m, char, nodes=True):
    t, s, v = CHART.gens()
    e = {c: (m + int(c in char))//2 for c in CELLS}
    line_orders, node_orders = [], {}
    for i, j in CELLS:
        # f=t^2 in chart x_1=1; evaluate the symmetric tensor at dt=v, ds=1.
        n = evaluate(poly, [t**2-i-j*s, 1, s], [2*t*v-j, 0, 1])
        line_orders.append(order(n) + int((i,j) in char) - 2*e[i,j])
    if nodes:
        node_orders = {q:shift+order(n) for q,shift,n in node_charts(poly,m,char)}
    return line_orders, node_orders


def verify_stored_forms():
    d = json.loads((DATA/"explicit_forms.json").read_text())
    z, a, b, u, p, q = SOURCE.gens()
    cub = polynomial(d["omega3_P"])
    quart = polynomial(d["tau_P9"])
    assert len(d["tau_P9"]) == 63 and max(abs(c) for _,_,c in d["tau_P9"]) == 38
    axis = {c for c in CELLS if c[0]**2+c[1]**2 == 1}
    incidence = z*u+a*p+b*q
    factors = (z*z-a*a)*(z*z-b*b)
    closed = (z*u**3 + a*p**3 + b*q**3) * factors
    assert not (cub-closed) % incidence
    for m, f, char in [(3,cub,axis), (4,quart,{(0,0)})]:
        lines, nodes = chart_orders(f, m, char)
        assert min(lines) >= 0
        for (z0,a0,b0), value in nodes.items():
            typ = "O" if z0 else "B" if a0*b0 else "A"
            want = {"O":0,"A":1,"B":-1} if m==3 else {"O":-2,"A":-1,"B":-1}
            assert value == want[typ]
        print("m =", m, "orders on lines", lines, "and exceptional curves", nodes)
    t,s,v = CHART.gens()
    restricted = quart.compose(CHART.constant(1),t,t*s-v,v,-s,CHART.constant(1),ctx=CHART)
    reduced, rem = divmod(restricted, (t**2-1)*((t*s-v)**2-1))
    assert not rem and reduced.degrees()[0] == 5
    basis = [polynomial(v) for v in d["H4_trivial"]]
    for f in basis:
        assert min(chart_orders(f, 4, set(), nodes=False)[0]) >= 0
    support = sorted(set.union(*(set(f.monoms()) for f in basis)))
    assert fmpz_mat([[f.to_dict().get(key,0) for key in support] for f in basis]).rank() == 6
    for record in json.loads((DATA/"more_forms.json").read_text()):
        char = set(map(tuple,record["T"]))
        assert min(chart_orders(polynomial(record["numerator"]), record["m"], char, nodes=False)[0]) >= 0
    print("rational quartic and quintic representatives and six-dimensional basis verified")


if __name__ == "__main__":
    from counts import verify_counts
    verify_stored_forms()
    verify_counts()
