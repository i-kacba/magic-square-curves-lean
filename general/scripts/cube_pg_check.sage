# Independent check of p_g = 114 for the resolution of the semi-magic cube fourfold X.
#
# X in P^8 (roots x_rs, cell values M_rs = x_rs^3 = P_r + Q_s) is cut out by the four rectangle
# cubics; K_X = O(3), h^0(O_X(3)) = 165 - 4 = 161.  X has canonical singularities except at the
# 54 points over the six K_{2,3}-points of P^4, which are cones over the (3,3) complete
# intersection threefolds (discrepancy -1).  A section of omega_X = O_X(3) extends to a
# holomorphic 4-form on a resolution iff it vanishes at those 54 points.  So
#     p_g(resolution) = 161 - rank( evaluation of the 165 cubic monomials at the 54 points ).
# general/FRAMEWORK.md Prop. 4.4 predicts 114, i.e. rank 47.
#
# Run:  sage general/scripts/cube_pg_check.sage     (exact over Q(zeta_3); seconds)
K.<w> = CyclotomicField(3)
R = PolynomialRing(K, ['x%d%d' % (r, s) for r in range(3) for s in range(3)])
x = matrix(R, 3, 3, R.gens())
eqs = [x[0,0]^3 + x[r,s]^3 - x[0,s]^3 - x[r,0]^3 for r in (1, 2) for s in (1, 2)]

# vertex values: rows 0,1,2 and columns 3,4,5; M_rs = u_r - u_{3+s}.
# K_{2,3}-point with singleton vertex v: u = indicator of v.
points = []
for v in range(6):
    u = [1 if t == v else 0 for t in range(6)]
    M = [[u[r] - u[3 + s] for s in range(3)] for r in range(3)]
    nz = [(r, s) for r in range(3) for s in range(3) if M[r][s] != 0]
    assert len(nz) == 3
    for e in cartesian_product([range(3)] * 3):
        if e[0] != 0:
            continue  # modulo the diagonal mu_3
        pt = {}
        for (r, s) in [(r, s) for r in range(3) for s in range(3)]:
            pt[(r, s)] = K(0)
        for (rs, ee) in zip(nz, e):
            val = M[rs[0]][rs[1]]          # +-1, its real cube root is itself
            pt[rs] = K(val) * w^ee
        points.append([pt[(r, s)] for r in range(3) for s in range(3)])
print("points:", len(points))
# sanity: the points lie on X and are singular points of X (Jacobian rank < 4)
J = matrix(R, [[e.derivative(g) for g in R.gens()] for e in eqs])
for p in points:
    assert all(e(p) == 0 for e in eqs)
    assert J.subs(dict(zip(R.gens(), p))).rank() < 4
mons = [m for m in (sum(R.gens())^3).monomials()]
assert len(mons) == 165
E = matrix(K, [[m(p) for m in mons] for p in points])
rk = E.rank()
print("rank of evaluation at the 54 points:", rk)
print("p_g(resolution) = 161 - rank =", 161 - rk)
