"""Bounds for the geometric Picard numbers of X~_A from the transcendental ranks of its pieces.

rho(X~_A) = b2 - sum_{|I|=6} T(K3_I) - sum_{|I|=8} T(Oct_I)   (REPORT.md, section 5)

T(K3_B) = 22 - rho(K3_B) for the six-line double plane K3_B; T(Oct_I) for the
double plane branched along 8 lines (p_g = 3, so 6 <= T <= 15 - t3(I)).

Three columns per six-line type:
  proven interval [T_lo, T_hi]   (reduction mod p upper bounds from k3pieces.json,
                                  lower bounds from explicit curves, the
                                  Stoll-Testa transfer for 6a/6c, the Kummer
                                  argument for 6p; see REPORT.md)
  value suggested by the Frobenius data (CM pattern => rho 20, no CM pattern => 19),
  which agrees with the ranks in Auel-Singer, Table 2, matched by node count.

  python surfaces/invariants/picard.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# type: (T_lo, T_hi, T_suggested)
T6 = {
    "6a": (2, 2, 2), "6c": (2, 2, 2),      # Stoll-Testa transfer (cuboid surface has rho = h11)
    "6p": (2, 2, 2),                       # Kummer surface of y^2 = x^6 - 1, CM by Q(sqrt(-3))
    "6e": (4, 4, 4), "6g": (4, 4, 4),      # 16 + t3 = 18 = rho(F_5-bar), rho(F_11-bar)
    "6n": (4, 5, 4),                       # rho(F_7-bar) = 18, lower bound 17
    "6b": (2, 3, 3),
    "6d": (2, 4, 2), "6k": (2, 4, 2),      # CM pattern Q(i)
    "6o": (2, 5, 2),                       # CM pattern Q(sqrt(-6))
    "6f": (2, 4, 3), "6j": (2, 4, 3), "6h": (2, 4, 3), "6i": (2, 4, 3),
    "6l": (2, 5, 3), "6m": (2, 5, 3),
}
T8_HI = {"8a": 9, "8b": 10, "8c": 11}     # 15 - t3(I)


def main():
    comp = json.load(open(os.path.join(HERE, "k3pieces.json")))["composition"]
    inv = {r["name"]: r for r in json.load(open(os.path.join(HERE, "invariants.json")))}
    out = {}
    print("| name | b2 | h^{1,1} | rho proven interval | rho if the suggested K3 ranks hold |")
    print("|---|---|---|---|---|")
    for name, c in comp.items():
        b2 = inv[name]["b2"]
        lo6 = sum(T6[t][0] for t in c["six_line_pieces"])
        hi6 = sum(T6[t][1] for t in c["six_line_pieces"])
        sg6 = sum(T6[t][2] for t in c["six_line_pieces"])
        lo8 = 6 * len(c["eight_line_pieces"])
        hi8 = sum(T8_HI[t] for t in c["eight_line_pieces"])
        rho_hi = b2 - lo6 - lo8
        rho_lo = b2 - hi6 - hi8
        sugg = b2 - sg6 - lo8 if not c["eight_line_pieces"] else None
        sugg_txt = str(sugg) if sugg is not None else "<= %d" % (b2 - sg6 - lo8)
        out[name] = {"rho_lower": rho_lo, "rho_upper": rho_hi, "h11": inv[name]["h11"],
                     "rho_suggested": sugg if sugg is not None else None,
                     "rho_suggested_upper": b2 - sg6 - lo8}
        print("| %s | %d | %d | %d .. %d | %s |" % (name, b2, inv[name]["h11"], rho_lo, rho_hi, sugg_txt))
    json.dump(out, open(os.path.join(HERE, "picard.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
