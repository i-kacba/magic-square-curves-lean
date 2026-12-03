"""Dictionary between our configuration names and the labels in the literature.

Seven and eight squares: Boyer's 7.I-7.VIII and 8.I-8.III (C. Boyer, "A search for 3x3
magic squares having more than six square integers", 2004, figs. 5 and 7).  Six squares:
Bremner's I-XVI (A. Bremner, "On squares of squares II", Acta Arith. 99 (2001), p. 290),
which Auel-Singer (arXiv:2609.09351, Table 2) use as their orbit numbers 1-16.

Both are read off the published pictures, given here as the released (non-square) board
cells (row, col), 0-based, rows top to bottom.  The script checks every label against
configurations.json and prints the dictionary.

  python surfaces/invariants/names.py
"""
import json
import os

from arrangement import BOARD

HERE = os.path.dirname(os.path.abspath(__file__))

BOYER = {  # released board cells, figs. 5 and 7 (white cells of fig. 5 = squares)
    "7.I": [(1, 0), (1, 2)], "7.II": [(1, 2), (2, 1)], "7.III": [(2, 1), (2, 2)],
    "7.IV": [(1, 0), (2, 2)], "7.V": [(2, 0), (2, 2)], "7.VI": [(0, 2), (2, 0)],
    "7.VII": [(1, 1), (2, 1)], "7.VIII": [(1, 1), (2, 2)],
    "8.I": [(2, 1)], "8.II": [(2, 2)], "8.III": [(1, 1)],
}
BREMNER = {  # black (non-square) cells of Bremner II, p. 290
    "I": [(1, 2), (2, 1), (2, 2)], "II": [(0, 0), (1, 1), (2, 2)], "III": [(1, 0), (1, 1), (1, 2)],
    "IV": [(0, 0), (0, 2), (2, 1)], "V": [(0, 0), (0, 1), (0, 2)], "VI": [(0, 0), (0, 2), (2, 2)],
    "VII": [(0, 0), (0, 1), (2, 1)], "VIII": [(0, 0), (1, 0), (2, 1)], "IX": [(0, 0), (0, 1), (1, 1)],
    "X": [(0, 0), (0, 1), (2, 0)], "XI": [(0, 0), (0, 1), (2, 2)], "XII": [(0, 0), (0, 2), (1, 1)],
    "XIII": [(0, 0), (1, 2), (2, 1)], "XIV": [(0, 1), (1, 0), (2, 1)], "XV": [(0, 0), (1, 1), (1, 2)],
    "XVI": [(0, 1), (1, 0), (1, 1)],
}
ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]


def name_of(released_board, cfg):
    cells = {BOARD[rc] for rc in released_board}
    for c in cfg["configurations"]:
        for A in c["orbit"]:
            rel = {cc for cc in BOARD.values()} - {tuple(x) for x in A}
            if rel == cells:
                return c["name"]
    raise ValueError(released_board)


def main():
    cfg = json.load(open(os.path.join(HERE, "configurations.json")))
    out = {}
    for lab, rel in BOYER.items():
        out[name_of(rel, cfg)] = lab
    for lab, rel in BREMNER.items():
        n = name_of(rel, cfg)
        assert n not in out, (n, lab)
        out[n] = "Bremner " + lab + " (Auel-Singer orbit %d)" % (ROMAN.index(lab) + 1)
    assert len(out) == 16 + 8 + 3
    for c in cfg["configurations"]:
        print(c["name"], out.get(c["name"], "-"))
    json.dump(out, open(os.path.join(HERE, "names.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
