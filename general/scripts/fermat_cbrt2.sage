# Rank and torsion of x^3 + y^3 = z^3 (y^2 = x^3 - 432) over Q(cbrt 2) (general/PART2.md section 4).
# Run:  sage general/scripts/fermat_cbrt2.sage    (about two minutes)
R.<x> = QQ[]
K.<c> = NumberField(x^3 - 2)
E = EllipticCurve(K, [0,0,0,0,-432])
print("torsion over Q(cbrt2):", E.torsion_order(), flush=True)
lb, ub = E.rank_bounds()
print("rank bounds over Q(cbrt2):", (lb, ub), flush=True)
pts = E.gens()
print("gens:", pts, flush=True)
