/* Character sums for the three eight-line double planes.
 * Input: p, r as arguments and one signed character byte for each F_(p^r) element.
 * Field elements use the polynomial basis, encoded as base-p digits.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static int power(int p, int degree) {
    int result = 1;
    for (int i = 0; i < degree; i++) result *= p;
    return result;
}

static int add(int left, int right, int p, int degree) {
    int value = 0;
    int place = 1;
    for (int i = 0; i < degree; i++) {
        value += place * ((left % p + right % p) % p);
        left /= p;
        right /= p;
        place *= p;
    }
    return value;
}

static int negate(int value, int p, int degree) {
    int result = 0;
    int place = 1;
    for (int i = 0; i < degree; i++) {
        result += place * ((p - value % p) % p);
        value /= p;
        place *= p;
    }
    return result;
}

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    const int p = atoi(argv[1]), r = atoi(argv[2]);
    if (p < 5 || p > 19 || r < 1 || r > 6) return 2;
    const int q = power(p, r), lo = power(p, r / 2), hi = q / lo;
    if (q > 150000) return 2;
    int8_t *chi = malloc(q), *all = malloc(q), *omit_zero = malloc(q), *omit_one = malloc(q);
    int *lo_sum = malloc((size_t)lo * lo * sizeof(int));
    int *hi_sum = malloc((size_t)hi * hi * sizeof(int));
    if (!chi || !all || !omit_zero || !omit_one || !lo_sum || !hi_sum) return 2;
    if (fread(chi, 1, q, stdin) != (size_t)q) return 2;

    for (int x = 0; x < lo; x++)
        for (int y = 0; y < lo; y++) lo_sum[x * lo + y] = add(x, y, p, r / 2);
    for (int x = 0; x < hi; x++)
        for (int y = 0; y < hi; y++) hi_sum[x * hi + y] = lo * add(x, y, p, (r + 1) / 2);
    for (int m = 0; m < q; m++) {
        const int right = chi[add(m, 1, p, r)], left = chi[add(m, p - 1, p, r)];
        all[m] = left * chi[m] * right;
        omit_zero[m] = left * right;
        omit_one[m] = left * chi[m];
    }

    int64_t a = 1, b = 1, c = 1; /* point (1:0:0) */
    for (int m = 0; m < q; m++) { /* D=0, S=1 */
        const int minus = chi[add(m, p - 1, p, r)], mid = chi[m], plus = chi[add(m, 1, p, r)];
        a += minus * mid * (plus != 0);
        b += minus * mid * (plus != 0);
        c += minus * (mid != 0) * plus;
    }
    for (int s = 0; s < q; s++) { /* D=1 */
        const int negs = negate(s, p, r);
        const int *ml = lo_sum + (negs % lo) * lo, *pl = lo_sum + (s % lo) * lo;
        const int *mh = hi_sum + (negs / lo) * hi, *ph = hi_sum + (s / lo) * hi;
        for (int h = 0, m = 0; h < hi; h++) {
            for (int l = 0; l < lo; l++, m++) {
                const int minus = all[mh[h] + ml[l]], plus = ph[h] + pl[l];
                const int unchanged = minus * all[m];
                a += unchanged * omit_zero[plus];
                b += unchanged * omit_one[plus];
                c += minus * omit_zero[m] * all[plus];
            }
        }
    }
    printf("%lld %lld %lld\n", (long long)a, (long long)b, (long long)c);
    return 0;
}
