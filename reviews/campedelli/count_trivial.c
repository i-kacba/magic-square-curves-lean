/* Enumerate the specified three-root box on one trivial twist.
   The four remaining cells are quadratics in the three integral roots.
   Read the root bound followed by four triples of coefficients. */
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    int bound, coefs[4][3], limit = 0;
    if (scanf("%d", &bound) != 1 || bound < 1 || bound > 600) return 1;
    for (int i = 0; i < 4; ++i) {
        int norm = 0;
        for (int j = 0; j < 3; ++j) {
            if (scanf("%d", &coefs[i][j]) != 1 || abs(coefs[i][j]) > 50) return 1;
            norm += abs(coefs[i][j]);
        }
        if (norm > limit) limit = norm;
    }
    limit *= bound * bound;
    unsigned char *square = calloc((size_t)limit+1, 1);
    if (!square) return 1;
    for (int j = 1; j*j <= limit; ++j) square[j*j] = 1;
    for (int x = 1; x <= bound; ++x) {
        for (int y = 1; y <= bound; ++y) {
            int fixed[4];
            for (int i = 0; i < 4; ++i) {
                fixed[i] = coefs[i][0]*x*x + coefs[i][1]*y*y;
            }
            for (int z = 1; z <= bound; ++z) {
                int i;
                for (i = 0; i < 4; ++i) {
                    int v = fixed[i] + coefs[i][2]*z*z;
                    if (v <= 0 || !square[v]) break;
                }
                if (i == 4) printf("%d %d %d\n", x, y, z);
            }
        }
    }
    free(square);
    return 0;
}
