/* Independent enumerator of the set A(S_B) of coprime triples 0<a<=b<c, a+b=c,
 * with a*b*c supported on the primes <= B, for c <= N.
 * Usage: abc B N  > triples.txt     (B in {7,13,19}; N <= 4e18/2)
 * Method: list all B-smooth integers <= N (sorted); for every pair a<=b of
 * smooth numbers with a+b<=N and gcd(a,b)=1, test a+b for B-smoothness by
 * trial division.  Written for this check, not derived from the
 * companion repository's code. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static const uint64_t PR[] = {2,3,5,7,11,13,17,19};
static int NP;

static int cmpu(const void *x, const void *y) {
    uint64_t a = *(const uint64_t *)x, b = *(const uint64_t *)y;
    return a < b ? -1 : a > b;
}

static uint64_t *L; static size_t nL, capL;
static void gen(int i, uint64_t v, uint64_t N) {
    if (i == NP) {
        if (nL == capL) { capL = capL ? 2 * capL : 1024; L = realloc(L, capL * sizeof *L); }
        L[nL++] = v; return;
    }
    for (;;) {
        gen(i + 1, v, N);
        if (v > N / PR[i]) break;
        v *= PR[i];
    }
}

static int smooth(uint64_t x) {
    for (int i = 0; i < NP; i++) while (x % PR[i] == 0) x /= PR[i];
    return x == 1;
}

static uint64_t gcd(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: abc B N\n"); return 2; }
    int B = atoi(argv[1]); uint64_t N = strtoull(argv[2], 0, 10);
    NP = 0; while (NP < 8 && PR[NP] <= (uint64_t)B) NP++;
    gen(0, 1, N);
    qsort(L, nL, sizeof *L, cmpu);
    fprintf(stderr, "B=%d N=%llu smooth numbers: %zu\n", B, (unsigned long long)N, nL);
    size_t count = 0; uint64_t maxc = 0;
    for (size_t i = 0; i < nL; i++) {
        uint64_t a = L[i];
        for (size_t j = i; j < nL; j++) {
            uint64_t b = L[j];
            if (b > N - a) break;
            if (gcd(a, b) != 1) continue;
            uint64_t c = a + b;
            if (smooth(c)) {
                printf("%llu %llu %llu\n", (unsigned long long)a, (unsigned long long)b, (unsigned long long)c);
                count++; if (c > maxc) maxc = c;
            }
        }
    }
    fprintf(stderr, "triples: %zu  max c: %llu\n", count, (unsigned long long)maxc);
    return 0;
}
