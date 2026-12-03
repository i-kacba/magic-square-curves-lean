# Degree of Phi: E1 x E2 -> P^2 (exotic track; see hourglass_certificate.py for Phi).
# Counts the solutions of Phi(e1, e2) = (a0 : a1 : a2) for a random rational point, excluding base points
# (Rabinowitsch variable s with s*t0 = 1), as the dimension of the zero-dimensional quotient ring.
# Run: nice -n 19 timeout 1800 sage exotic/scripts/phi_degree.sage
R.<u1, v1, u2, v2, s> = QQ[]
t0 = u1^2*u2 - 2*u1*u2^2 + 1
t1 = -2*v1*v2
t2 = -(u1^2*u2^2 + u1 - 2*u2)
for (a0, a1, a2) in [(3, 5, -7), (2, -11, 13)]:
    I = R.ideal([v1^2 - (u1^3 - 1), v2^2 - u2*(u2^3 - 1),
                 a0*t1 - a1*t0, a0*t2 - a2*t0, s*t0 - 1])
    print("target", (a0, a1, a2), " dim", I.dimension(), " number of solutions (with multiplicity):",
          I.vector_space_dimension())
    # radical: distinct solutions
    print("   distinct:", I.radical().vector_space_dimension())
