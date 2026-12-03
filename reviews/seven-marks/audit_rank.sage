# Separate PARI's rank bound from eclib's saturation of the given points.
E = EllipticCurve([-154^2, 0])
G = [E(-98, 1176), E(350, 5880)]
lo, hi, s, pts = E.pari_curve().ellrank()
assert (lo, hi) == (2, 2)
print("PARI ellrank:", (lo, hi, s, pts))
assert E.torsion_subgroup().invariants() == (2, 2)
sat, index, regulator = E.saturation(G, max_prime=-1, verbose=True)
assert index == 1
print("saturated generators:", sat, "index:", index, "regulator:", regulator)
