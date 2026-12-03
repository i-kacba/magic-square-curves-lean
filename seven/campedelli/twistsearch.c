/* Search rational points on a twist X_A^d : d_c x_c^2 = l_c (c in A), |A| = 7.
 *
 * Three cells a, b, c of A with independent forms are written as d_a x^2, d_b y^2, d_c z^2; then
 * det * (m, S, D) = adj(M) (d_a x^2, d_b y^2, d_c z^2) and every other cell e of A has
 *     v_e = det * l_e = k_e0 x^2 + k_e1 y^2 + k_e2 z^2      (k_ei = (f_e adj M)_i * d_i),
 * and the condition is: v_e * det * d_e is a positive perfect square.
 * Usage: twistsearch N det  k00 k01 k02 t0  k10 k11 k12 t1  k20 k21 k22 t2  k30 k31 k32 t3
 *        (t_e = det * d_e); prints "x y z" for every solution with 1 <= x, y, z <= N, gcd(x, y, z) = 1.
 * Exact 64-bit integer arithmetic (the driver checks the bounds); square test by integer sqrt.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>

static int is_square(int64_t v) {
    if (v <= 0) return 0;
    int64_t r = (int64_t) sqrtl((long double) v);
    while (r * r > v) r--;
    while ((r + 1) * (r + 1) <= v) r++;
    return r * r == v;
}

static int64_t gcd(int64_t a, int64_t b) {
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a < 0 ? -a : a;
}

int main(int argc, char **argv) {
    if (argc != 19) { fprintf(stderr, "bad args\n"); return 2; }
    int64_t N = atoll(argv[1]);
    int64_t k[4][3], t[4];
    for (int e = 0; e < 4; e++) {
        for (int i = 0; i < 3; i++) k[e][i] = atoll(argv[3 + 4 * e + i]);
        t[e] = atoll(argv[3 + 4 * e + 3]);
    }
    long long count = 0;
    for (int64_t x = 1; x <= N; x++) {
        int64_t x2 = x * x;
        for (int64_t y = 1; y <= N; y++) {
            int64_t y2 = y * y, gxy = gcd(x, y);
            int64_t p0 = k[0][0] * x2 + k[0][1] * y2;
            int64_t p1 = k[1][0] * x2 + k[1][1] * y2;
            for (int64_t z = 1; z <= N; z++) {
                int64_t z2 = z * z;
                if (!is_square((p0 + k[0][2] * z2) * t[0])) continue;
                if (!is_square((p1 + k[1][2] * z2) * t[1])) continue;
                if (!is_square((k[2][0] * x2 + k[2][1] * y2 + k[2][2] * z2) * t[2])) continue;
                if (!is_square((k[3][0] * x2 + k[3][1] * y2 + k[3][2] * z2) * t[3])) continue;
                if (gcd(gxy, z) != 1) continue;
                printf("%lld %lld %lld\n", (long long) x, (long long) y, (long long) z);
                count++;
            }
        }
    }
    fprintf(stderr, "solutions %lld\n", count);
    return 0;
}
