"""Exact thresholds for curves of geometric genus g <= 1 on the seven- and eight-square resolutions
(PART4.md section 1), from Miyaoka's Theorem 1.3 (i) with the parameter alpha optimised over [0, 1]:

  M(alpha) = (alpha^2/2) A - 2 alpha B + c >= 0  for all alpha in [0, 1],
  A = Y^2 + 3 K.Y - 6(g-1),  B = K.Y - 3(g-1),  c = 3 c2 - K^2  (224 for k = 7, 640 for k = 8).

Reports: the largest K.Y of a negative curve (Y^2 in [-2-K.Y, -1], Y^2 = K.Y mod 2); the smallest admissible
Y^2 >= 0 for given K.Y; the same inequality on a Campedelli quotient (c = 28) for a curve meeting none of its
seven translates.

  python surfaces/invariants/region.py
"""
import json
import os
from fractions import Fraction as Fr
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))


def ok(Y2, KY, g, c):
    A, B = Fr(Y2 + 3 * KY - 6 * (g - 1)), Fr(KY - 3 * (g - 1))
    vals = [Fr(c), A / 2 - 2 * B + c]
    if A > 0 and 0 <= 2 * B / A <= 1:
        vals.append(c - 2 * B * B / A)
    return min(vals) >= 0


def max_negative(g, c, kmax, step=1):
    """step = 2 on eight cells, where K = 2H makes K.Y even."""
    best = None
    for KY in range(step, kmax, step):
        for Y2 in range(-2 - KY, 0):
            if (Y2 - KY) % 2 == 0 and 2 * g - 2 - KY <= Y2 and ok(Y2, KY, g, c):
                best = KY
                break
    return best


def min_nonneg(KY, g, c):
    for Y2 in range(0, KY * KY + 1):
        if (Y2 - KY) % 2 == 0 and ok(Y2, KY, g, c):
            return Y2


def main():
    out = {}
    for k, c, kmax, step in ((7, 224, 600, 1), (8, 640, 1400, 2)):
        out["k=%d" % k] = {"max K.Y, negative, genus 0": max_negative(0, c, kmax, step),
                           "max K.Y, negative, genus 1": max_negative(1, c, kmax, step)}
    # smooth rational curves: Y^2 = -2 - K.Y
    out["k=7"]["max K.Y, smooth rational"] = max(KY for KY in range(1, 600) if ok(-2 - KY, KY, 0, 224))
    # Y^2 >= 0 on seven squares: smallest admissible Y^2 and the Hodge bound K.Y^2/16
    table = []
    for KY in (100, 200, 300, 332, 334, 336, 338, 400, 448, 600, 1000, 2000):
        table.append({"K.Y": KY, "min Y^2 (g=0)": min_nonneg(KY, 0, 224), "min Y^2 (g=1)": min_nonneg(KY, 1, 224),
                      "Hodge max Y^2": KY * KY // 16})
    out["k=7, Y^2 >= 0"] = table
    # Campedelli quotient S = X~/H (K^2 = 2, c2 = 10, c = 28), Y with trivial stabiliser in H, C its image:
    # C^2 = Y^2 + T, T = sum_{h != 1} Y.hY.  Hodge index on Y - hY (orthogonal to K) gives Y.hY >= Y^2, so
    # C^2 >= 8 Y^2.  If Y meets none of its seven translates (T = 0) then C^2 = Y^2 <= 0, and Miyaoka on S
    # bounds K.Y: largest K.Y with an admissible C^2 in [2g - 2 - K.Y, 0].
    camp = {}
    for g in (0, 1):
        camp["genus %d" % g] = max(KY for KY in range(1, 800)
                                   if any((Y2 - KY) % 2 == 0 and ok(Y2, KY, g, 28)
                                          for Y2 in range(2 * g - 2 - KY, 1)))
    out["Campedelli, Y disjoint from its translates: max K.Y"] = camp
    json.dump(out, open(os.path.join(HERE, "region.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
