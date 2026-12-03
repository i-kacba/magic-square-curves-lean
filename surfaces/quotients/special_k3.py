"""List (in the coordinates of each configuration A) the quotients of the seven-square surfaces that are K3 (or Enriques)
surfaces although all seven lines branch ("seven-line K3s"), and the maximal
ones, with their Q4 points and the line through them.

Run:  python special_k3.py > special_k3.txt
"""
from collections import defaultdict

from arrangement import D4, FULL, POINTS, act, bits, cellname, popcount, setname, normalize, cross
from catalogue import canon_W, dim, invariants, main


def line_through(p, q):
    return normalize(cross(p, q))


def cell_of_line(L):
    for c in range(9):
        from arrangement import form
        if normalize(form(c)) == L:
            return cellname(c)
    return None


if __name__ == '__main__':
    reps7, catalogue, per_A = main()
    names = {A: f"A{k + 1}" for k, A in enumerate(reps7)}
    for A in reps7:
        classes = per_A[A]
        # key_A: the class representative in the coordinates of A (inv is computed on it)
        found = [(key_A, inv) for key_A, (key, inv) in classes.items()
                 if inv['n'] == 7 and inv['kind'].startswith(('K3', 'Enriques'))]
        found.sort(key=lambda x: -x[1]['r'])
        print(f"{names[A]} (released {setname(FULL ^ A)}): {len(found)} seven-line K3/Enriques quotients up to Stab(A)")
        for key, inv in found:
            if inv['r'] < 3:
                continue
            q = [tuple(p) for p in inv['q4']]
            L = line_through(q[0], q[1])
            print(f"  r={inv['r']} {inv['kind']}, sing {inv['sings']}, Q4 points {q}, line through them {L}"
                  f" = cell {cell_of_line(L)}")
            gens = []
            W = set(key)
            # print a basis
            basis = []
            span = {0}
            for T in sorted(W, key=lambda T: (popcount(T), T)):
                if T not in span:
                    basis.append(T)
                    span |= {s ^ T for s in span}
            print('     basis:', '; '.join(setname(T) for T in basis))
        print()
