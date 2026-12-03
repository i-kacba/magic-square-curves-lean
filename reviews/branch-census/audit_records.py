"""Exact equation matching and a check of Theorem P on Q-defined plane images."""
import json
from collections import Counter
from math import gcd, isqrt, prod

from sage.all import QQ, QQbar, ZZ, PolynomialRing, sage_eval
from audit_patterns import CENSUS, ROOT, CELLS, SYMMETRIES, act, normal, on

LOW = ROOT / "search/low-degree"
UV = PolynomialRing(QQbar, "t")
t = UV.gen()
YZ = PolynomialRing(QQ, "y")
XYZ = PolynomialRing(QQbar, ("m", "S", "D"))
m, S, D = XYZ.gens()


def load(path):
    return json.loads(path.read_text())


def value(expr, locals_, ring):
    return ring(sage_eval(expr, locals=locals_))


def square_class(q):
    q = QQ(q)
    n = ZZ(q.numerator()*q.denominator())
    return int(n.sign()) * prod(int(p) for p,e in abs(n).factor() if e % 2)


def class_group(relations):
    out = {1}
    for data in relations:
        out |= {square_class(x*QQ(data["kappa"])) for x in out}
    return sorted(out)


def tag(F):
    terms = sorted(F.dict().items())
    den = terms[0][1]
    return tuple((tuple(k), v/den) for k, v in terms)


def normalized_transport(F, cells, transform):
    swap, a, b = transform
    fa, fb = (b*D, a*S) if swap else (a*S, b*D)
    return tag(F(m, fa, fb)), tuple(sorted(act(c, transform) for c in cells))


def equation_entries():
    actual = {1: [], 2: [], 3: []}
    for run in load(CENSUS)["runs"]:
        d = run["degree"]
        if run["kind"] != "rational" or d not in actual:
            continue
        cells = tuple(map(tuple, run["cells"]))
        for curve in run["curves"]:
            f = curve["parametrisation_field"]
            aa = [QQbar(0)] if f == "QQ" else YZ(f).roots(QQbar, multiplicities=False)
            Fs = [value(curve["equation"], {"m":m,"S":S,"D":D,"a":a}, XYZ) for a in aa]
            actual[d].append((Fs, cells, run, curve, aa[0]))
    return actual


def match(actual):
    refs = {1: [], 2: []}
    for name in ("lines", "conics"):
        d = 1 if name == "lines" else 2
        for r in load(LOW / f"census_{name}.json")["records"]:
            if r["k"] < 7:
                continue
            eq = r["curve"]["equation"]
            F = sum(a*x for a, x in zip(eq, (m,S,D))) if d == 1 else value(
                eq.split("=")[0], {"m":m,"S":S,"D":D}, XYZ)
            refs[d].append((F, tuple(map(tuple, r["cells"])), r["genus"], False,
                            class_group(r.get("relations", []))))
    for r in load(LOW / "quadratic_conics_relative.json")["joint_orbits"]:
        if r["k"] < 7:
            continue
        a = QQbar(r["d"]).sqrt()
        matrix = [QQ(u)+QQ(v)*a for u,v in r["matrix_exact"]]
        F = XYZ(sum((m,S,D)[i]*(m,S,D)[j]*matrix[3*i+j] for i in range(3) for j in range(3)))
        refs[2].append((F, tuple(map(tuple, r["cells"])), r["genus"], True, None))
    for degree in (1, 2):
        used = set()
        groups_checked = set()
        distinct = Counter()
        for Fs, cells, run, cv, _ in actual[degree]:
            orbit = [normalized_transport(F, cells, g) for F in Fs for g in SYMMETRIES]
            landed = [i for i, (F, cc, genus, ext, group) in enumerate(refs[degree]) if (tag(F), cc) in orbit]
            assert landed, (degree, run["config"], cv["equation"])
            for i in landed:
                _, _, g, ext, group = refs[degree][i]
                assert g == cv["lift"]["genus"] and ext != cv["equation_defined_over_Q"]
                if cv["parametrisation_field"] == "QQ":
                    assert group == cv["lift"]["kappa"]["group"], (degree, run["config"], cv["equation"])
                    groups_checked.add(i)
                if i not in used:
                    distinct[ext] += 1
                used.add(i)
        assert len(used) == len(refs[degree])
        assert distinct == (Counter({False:65}) if degree == 1 else Counter({False:38, True:14}))
        print("Matched exact equations and genera, degree", degree, dict(distinct),
              "rational square-class groups compared", len(groups_checked), flush=True)


def is_square(x):
    x = QQ(x)
    return x > 0 and isqrt(int(x.numerator()))**2 == x.numerator() and isqrt(int(x.denominator()))**2 == x.denominator()


def check_p(actual):
    totals = Counter()
    violations = []
    for degree in (1, 2, 3):
        for _, cells, run, cv, a in actual[degree]:
            if len(cells) not in (7, 8) or not cv["equation_defined_over_Q"]:
                continue
            polynomials = [value(p, {"a":a,"t":t}, UV) for p in cv["parametrisation"]]
            mults = {}
            for n, (i,j) in enumerate(cells):
                f = polynomials[0]+i*polynomials[1]+j*polynomials[2]
                assert f
                for root, mult in f.roots():
                    if mult % 2:
                        mults[root] = mults.get(root, 0) | (1 << n)
                if (degree-f.degree()) % 2:
                    mults[None] = mults.get(None, 0) | (1 << n)
            assert len(mults) == cv["lift"]["B"]
            if not mults:
                totals["B=0"] += 1
                continue
            rat = []
            free = 0
            for x in mults:
                p = [f[degree] if x is None else f(x) for f in polynomials]
                u = next(v for v in p if v)
                p = [v/u for v in p]
                if sum(on(p,c) for c in CELLS) < 2:
                    free += 1
                    continue
                try:
                    q = [QQ(v) for v in p]
                except (ValueError,TypeError):
                    free += 1
                    continue
                # The image is a smooth conic or a line: a rational image
                # point is a rational place even in a non-Q parametrisation.
                g = 1
                for v in q:
                    g = g * int(v.denominator()) // gcd(g, int(v.denominator()))
                rat.append(normal(tuple(int(g*v) for v in q)))
            if free > 2:
                totals["three or four free"] += 1
                continue
            rels = [n for n in range(1,1<<len(cells)) if n.bit_count()%2 == 0
                    and all((mask & n).bit_count()%2 == 0 for mask in mults.values())]
            forced = True
            for p in rat:
                for n in rels:
                    val = 1
                    for j, (i,k) in enumerate(cells):
                        if n >> j & 1:
                            val *= p[0]+i*p[1]+k*p[2]
                    if val and not is_square(val):
                        forced = False
            good_line = any(all(a*p[1]+b*p[2] == 0 for p in rat) for a,b in ((1,0),(0,1),(1,1),(1,-1)))
            totals["forced nontrivial" if not forced else "forced trivial"] += 1
            if forced and not good_line:
                violations.append((run["config"], cv["equation"], free, rat))
    print("Theorem P:", dict(totals), "violations:", violations, flush=True)
    assert not violations


if __name__ == "__main__":
    entries = equation_entries()
    match(entries)
    check_p(entries)
