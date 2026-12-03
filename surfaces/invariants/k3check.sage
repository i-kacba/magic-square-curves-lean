# Independent check (Sage's own finite fields) of the anti-invariant Frobenius traces
#   S_B(q) = sum_{P in P^2(F_q)} chi_q( prod_{c in B} l_c(P) )
# for the six-line types 6e (p = 5) and 6g (p = 11), r = 1, 2, 3, and of the resulting
# characteristic polynomials on H^2_- (dimension 4).  Compare with k3pieces.json.
#   cd surfaces/invariants && sage k3check.sage
import json, os
HERE = os.getcwd()  # run from surfaces/invariants: cd surfaces/invariants && sage k3check.sage
cfg = json.load(open(os.path.join(HERE, "configurations.json")))
six = {c["name"]: [tuple(x) for x in c["cells"]] for c in cfg["configurations"] if c["k"] == 6}
ref = json.load(open(os.path.join(HERE, "k3pieces.json")))["six_line_types"]

def S(B, q):
    F = GF(q, 'a')
    tot = 0
    pts = [(F(1), s, d) for s in F for d in F] + [(F(0), F(1), d) for d in F] + [(F(0), F(0), F(1))]
    for (m, s, d) in pts:
        v = prod(m + i*s + j*d for (i, j) in B)
        if v != 0:
            tot += 1 if v.is_square() else -1
    return tot

R.<t> = QQ[]
for name, p in (("6e", 5), ("6g", 11), ("6n", 7)):
    B = six[name]
    vals = [S(B, p^r) for r in (1, 2, 3)]
    print(name, p, "Sage:", vals, " k3pieces.json:", ref[name]["primes"][str(p)]["S"])
    # power sums of beta = alpha/p, Newton
    pw = [QQ(vals[r]) / p^(2*(r+1)) * p^(r+1) for r in range(3)]
    e1 = pw[0]; e2 = (e1*pw[0] - pw[1])/2; e3 = (e2*pw[0] - e1*pw[1] + pw[2])/3
    d = ref[name]["d"]
    for sigma in (1, -1):
        E = [1, e1, e2, e3] + [None]*(d-3)
        if d == 4:
            E = [1, e1, e2, sigma*e1, sigma]
            if E[3] != e3: continue
        elif d == 5:
            E = [1, e1, e2, sigma*e2, sigma*e1, sigma]
            if E[3] != e3: continue
        Q = sum((-1)^j * E[j] * t^(d-j) for j in range(d+1))
        print("   sigma", sigma, "Q =", Q.factor(), " roots on unit circle:",
              all(abs(abs(z) - 1) < 1e-9 for z in Q.change_ring(CC).roots(multiplicities=False)))
