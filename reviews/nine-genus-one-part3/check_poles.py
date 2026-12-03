"""Verify the hourglass quadratic ranks via exact coefficient matrices."""

import sys
from itertools import combinations
from pathlib import Path

from flint import nmod_mat

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"reviews/nine-genus-one"))
from upper import blocks, CELLS, PRIME

HG = [c for c in CELLS if c[0]*c[1] != -1]


def nullity(T, twist):
    a = (twist+6-len(T))//2
    if a<0:
        return 0
    matrix = []
    for cell in HG:
        ncols, rows = blocks(a,2,cell)
        bound = 2-(cell in T)
        matrix.extend(row for (f,v,_), row in rows.items() if 2*f+v<bound)
    return ncols - nmod_mat(matrix,PRIME).rank()


def main():
    for twist, expected in [(0,0),(3,155),(4,344)]:
        total, trivial = 0, None
        for size in range(twist%2,8,2):
            for T in combinations(HG,size):
                # The numerator degree is (twist+6-|T|)/2.
                value = nullity(T,twist)
                total += value
                if size==0:
                    trivial = value
        # Riemann-Roch on the reflexive sheaf: the smooth-resolution
        # polynomial plus the length-six correction at each of 24 nodes.
        chi = -280+24*twist+24*twist*twist+24*6
        print("twist",twist,"nullity",total,"trivial",trivial,"chi",chi,flush=True)
        assert total == expected


if __name__ == "__main__":
    main()
