/* Temps de calcul par etape (section 4, performances), en C seul.
 * Usage : ./bin/bench_svd [nmax] ; matrices carrees aleatoires complexes,
 * puis reelles (chemin reel de svd). */
/* clock_gettime (0chrono.h) en -std=c99 strict sous Linux. */
#if defined(__linux__) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L
#endif

#include <complex.h>
#include <stdio.h>
#include <stdlib.h>
#include "svd.h"
#include "0chrono.h"

static double aleatoire(void) { return 2.0 * rand() / RAND_MAX - 1.0; }

int main(int argc, char *argv[])
{
    int nmax = argc > 1 ? atoi(argv[1]) : 1000;
    srand(1170u);
    printf("%6s %10s | %9s %9s %9s %9s %9s | %9s %9s | %6s\n", "n", "mode",
           "bidiag", "reelle", "QR", "assemb.", "total", "t/n^3", "pas/n", "dNul");
    for (int n = 100; n <= nmax; n += (n < 400 ? 100 : 200)) {
        double complex *A = malloc((size_t)n * n * sizeof *A);
        double complex *U = malloc((size_t)n * n * sizeof *U);
        double complex *V = malloc((size_t)n * n * sizeof *V);
        double *s = malloc((size_t)n * sizeof *s);
        double complex *Ar = malloc((size_t)n * n * sizeof *Ar);
        for (size_t k = 0; k < (size_t)n * n; ++k) A[k] = aleatoire() + I * aleatoire();
        for (size_t k = 0; k < (size_t)n * n; ++k) Ar[k] = creal(A[k]);
        for (int mode = 0; mode < 4; ++mode) {
            const double complex *M = (mode < 2) ? A : Ar;
            static const char *noms[4] = {"C valeurs", "C complete", "R valeurs", "R complete"};
            double t0 = chrono();
            int st = (mode % 2) ? svd(n, n, M, n, s, U, n, V, n) : svd(n, n, M, n, s, NULL, 0, NULL, 0);
            double t = chrono() - t0;
            if (st != 0) { printf("echec (%d)\n", st); return 1; }
            StatsSVD S = statsSVD;
            printf("%6d %10s | %9.4f %9.4f %9.4f %9.4f %9.4f | %9.2e %9.2f | %6d\n", n,
                   noms[mode], S.tempsBidiag, S.tempsReelle, S.tempsQR,
                   S.tempsAssemblage, t, t / ((double)n * n * n), (double)S.nbPas / n,
                   S.nbDiagNulle);
        }
        free(A); free(Ar); free(U); free(V); free(s);
    }
    return 0;
}
