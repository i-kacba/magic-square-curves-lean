"""All known twisted symmetric differentials with their orders along the exceptional curves (PART4.md, section 2).

usage:  python3 formtable.py            (prints the table; no arithmetic beyond bookkeeping)

A *form record* is (name, m, j, T, o) with m the degree, -j*h the twist (j >= 0), T the character (set of
cells) and o = (o_P) the orders of vanishing along the exceptional curves over the eight triple points, in the
order A1, A2, B1, B2, O1, O2, O3, O4 (negative = pole).  The records come from
  * the order vectors of degrees 4..9 (data/polevec_*.json; one representative per orbit of characters,
    expanded here over the dihedral group of the grid),
  * omega_3 (orders +1 at A, -1 at B, 0 at O; Part 1, section 7) and tau (twist -h; orders -1 at A, B, -2 at O).

On a curve C of geometric genus 1 with plane image of degree d and multiplicities m_P, a form restricts to a
section of a line bundle of degree -(n/2) * (j*d + sum_P o_P m_P)  (Part 1, Proposition 3.3).  So with
    s = j*d + sum_P o_P m_P:
  s > 0:  the form vanishes identically on C                                              ("V");
  s = 0, j = 0 and o_P = 0 wherever m_P > 0:  a constant multiple of dz^m on C              ("K");
  s = 0 otherwise:  f * dz^m with f a rational function on C whose divisor is prescribed by
          the passages through the exceptional curves (and by h if j > 0); not a constant   ("D").
"""
import json
import os

here = os.path.dirname(os.path.abspath(__file__))
NAMES = ("A1", "A2", "B1", "B2", "O1", "O2", "O3", "O4")
# the dihedral group of the grid: r = (x1 -> -x1), s = (x1 <-> x2); action on cells and on triple points
R_PTS = {"A1": "A1", "A2": "A2", "B1": "B2", "B2": "B1", "O1": "O2", "O2": "O1", "O3": "O3", "O4": "O4"}
S_PTS = {"A1": "A2", "A2": "A1", "B1": "B1", "B2": "B2", "O1": "O3", "O3": "O1", "O2": "O4", "O4": "O2"}


def r_cell(c):
    return (-c[0], c[1])


def s_cell(c):
    return (c[1], c[0])


def group():
    """The eight elements as (cell map, point map) pairs."""
    elems = []
    for k in range(4):
        for f in range(2):
            def cell(c, k=k, f=f):
                for _ in range(k):
                    c = r_cell(s_cell(c))          # rotation of order 4
                if f:
                    c = r_cell(c)
                return c

            def pt(P, k=k, f=f):
                for _ in range(k):
                    P = R_PTS[S_PTS[P]]
                if f:
                    P = R_PTS[P]
                return P
            elems.append((cell, pt))
    return elems


GROUP = group()
PT_PERMS = sorted({tuple(NAMES.index(pt(P)) for P in NAMES) for _, pt in GROUP})


def orbit(m):
    """Orbit of a multiplicity vector under the dihedral group (m indexed like NAMES)."""
    out = set()
    for perm in PT_PERMS:
        v = [0] * 8
        for k in range(8):
            v[perm[k]] = m[k]
        out.add(tuple(v))
    return out


def load_forms():
    forms = {}

    def add(name, m, j, T, o):
        key = (m, j, tuple(sorted(T)), tuple(o))
        forms.setdefault(key, name)

    datadir = os.path.join(here, "..", "data")
    for fn in sorted(os.listdir(datadir)):
        if not fn.startswith("polevec_"):
            continue
        for rec in json.load(open(os.path.join(datadir, fn))):
            m, j = rec["m"], -rec["n"]
            T = [tuple(c) for c in rec["T"]]
            for vec in rec["vectors"]:
                o = dict(zip(rec["points"], vec["orders"]))
                for cell, pt in GROUP:
                    T2 = sorted(cell(c) for c in T)
                    o2 = {pt(P): o[P] for P in NAMES}
                    add("m%d j%d %s" % (m, j, "".join("(%d,%d)" % c for c in T2) or "trivial"),
                        m, j, T2, [o2[P] for P in NAMES])
    # omega_3: character {(+-1,0), (0,+-1)}; tau: character {centre}, twist -h
    add("omega_3", 3, 0, [(-1, 0), (0, -1), (0, 1), (1, 0)], [1, 1, -1, -1, 0, 0, 0, 0])
    add("tau", 4, 1, [(0, 0)], [-1, -1, -1, -1, -2, -2, -2, -2])
    return [(name,) + key for key, name in forms.items()]


def status(form, d, mult):
    """'V' (vanishes), 'K' (non-zero constant multiple of dz^m, or zero), 'D' (degree 0 but with zeros and
    poles prescribed on the exceptional curves: a function with known divisor, NOT a constant) or ''."""
    _, m, j, T, o = form
    s = j * d + sum(a * b for a, b in zip(o, mult))
    if s > 0:
        return "V"
    if s < 0:
        return ""
    return "K" if j == 0 and all(a == 0 for a, b in zip(o, mult) if b) else "D"


if __name__ == "__main__":
    forms = load_forms()
    print("%d form records (all characters)" % len(forms))
    by = {}
    for f in forms:
        by.setdefault((f[1], f[2]), []).append(f)
    for (m, j), lst in sorted(by.items()):
        print("  degree %d, twist -%dh: %d records in %d characters" % (m, j, len(lst), len({f[3] for f in lst})))
    # forms regular (o >= 0) on a support: counts for all 255 supports up to symmetry
    seen = set()
    print("\nsupport: forms with o_P >= 0 on it [vanishing on every curve with that exact support / constant]")
    for mask in range(1, 256):
        sup = tuple(1 if mask >> k & 1 else 0 for k in range(8))
        rep = min(orbit(sup))
        if rep in seen:
            continue
        seen.add(rep)
        V = [f for f in forms if all(f[4][k] >= 0 for k in range(8) if rep[k]) and
             (f[2] > 0 or any(f[4][k] > 0 for k in range(8) if rep[k]))]
        K = [f for f in forms if f[2] == 0 and all(f[4][k] == 0 for k in range(8) if rep[k])]
        print("  %-26s V: %3d  K: %3d   %s" % (" ".join(NAMES[k] for k in range(8) if rep[k]), len(V), len(K),
                                               "; ".join(sorted({"m%d" % f[1] for f in V}))))
    print("supports up to symmetry:", len(seen))
