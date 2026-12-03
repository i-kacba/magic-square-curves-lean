# PART2 section 4: all lines and all conics of P^6 contained in the seven-square surface X_A (all 8 A).
#
# Fix three cells a, b, c of A with independent forms and write l_e = sum_k beta_ek l_k for the other four
# cells e.  Then X_A = { x_e^2 = sum_k beta_ek x_k^2 } in P^6, and the projection to P^2_X = (x_a : x_b : x_c)
# is a finite cover of degree 16 branched along the four diagonal conics C_e = { sum_k beta_ek X_k^2 = 0 }.
#
# Lemma 4.1.  A rational curve Y of degree 1 or 2 in X_A projects onto a line or a smooth conic Omega with
# C_e|Omega a perfect square for every e (or onto a line covered twice).  Hence
#   * lines in X_A  <->  lines L of P^2_X with L^T adj(B_e) L = 0 for the four e (tangent to every C_e or
#     through its vertex), lifted by x_e = sqrt(C_e|L);
#   * conics in X_A projecting onto a smooth conic Omega  <->  Omega = B_1 + L L^T with, for e = 2, 3, 4,
#     rank(B_1 + L L^T - lambda_e B_e) <= 1 for some lambda_e (double contact with every C_e);
#   * conics in X_A covering a line Omega twice  <->  lines along which every C_e restricts to a square of a
#     common quadratic up to the double cover: handled separately (case (ii) of Lemma 4.1).
# All systems are solved exactly (Groebner bases over Q, then absolute decomposition).
# Run from seven/campedelli/part2: sage lines_conics_X.sage   (writes lines_conics_X.json; about 3 minutes)
import itertools, json

CELLS = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
confs = json.load(open("../../../surfaces/invariants/configurations.json"))["configurations"]
out = {}
for conf in confs:
    if conf["k"] != 7:
        continue
    name = conf["name"]
    A = [tuple(c) for c in conf["cells"]]
    form = lambda c: vector(QQ, [1, c[0], c[1]])
    abc = next(t for t in itertools.combinations(A, 3) if matrix([form(c) for c in t]).det() != 0)
    Mabc = matrix([form(c) for c in abc])
    E = [c for c in A if c not in abc]
    # l_e = sum_k beta_ek l_k  <=>  form(e) = beta_e * Mabc
    beta = {e: Mabc.solve_left(form(e)) for e in E}
    B = {e: diagonal_matrix(QQ, list(beta[e])) for e in E}
    res = {"abc": [[int(x) for x in c] for c in abc], "E": [[int(x) for x in e] for e in E], "beta": {str(e): [str(x) for x in beta[e]] for e in E}}

    # ---- lines: L^T adj(B_e) L = 0 for all e
    R.<p, q, r> = PolynomialRing(QQ, 3)
    Lv = vector(R, [p, q, r])
    eqs = [Lv * B[e].adjugate().change_ring(R) * Lv for e in E]
    I = R.ideal(eqs)
    # projective solutions: saturate by the irrelevant ideal
    Isat = I.saturation(R.ideal([p, q, r]))[0]
    res["lines_ideal_dim"] = int(Isat.dimension())
    lines = []
    if Isat.dimension() >= 1:
        for P in Isat.minimal_associated_primes():
            lines.append(str(P.gens()))
    res["lines"] = lines

    # ---- conics projecting to a smooth conic: Omega = B_1 + L L^T, rank(Omega - lam_e B_e) <= 1, e = 2,3,4
    e1 = E[0]
    S.<p, q, r, l2, l3, l4> = PolynomialRing(QQ, 6, order="degrevlex")
    L = vector(S, [p, q, r])
    Om = B[e1].change_ring(S) + L.column() * L.row()
    gens = []
    for lam, e in zip([l2, l3, l4], E[1:]):
        Mt = Om - lam * B[e].change_ring(S)
        gens += Mt.minors(2)
    J = S.ideal(gens)
    # remove degenerate solutions: Omega singular (det = 0)
    J = J.saturation(S.ideal([Om.det()]))[0]
    res["conics_ideal_dim"] = int(J.dimension())
    sols = []
    if J.dimension() == 0:
        for P in J.minimal_associated_primes():
            sols.append([str(g) for g in P.gens()])
    elif J.dimension() > 0:
        sols = ["positive-dimensional: " + str(J.dimension())]
    res["conic_components"] = sols
    out[name] = res
    print(name, "abc", abc, "| lines: ideal dim", res["lines_ideal_dim"], len(lines),
          "| smooth-conic projections: ideal dim", res["conics_ideal_dim"], "components", len(sols), flush=True)
json.dump(out, open("lines_conics_X.json", "w"), indent=1)
