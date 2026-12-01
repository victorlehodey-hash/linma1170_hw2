/* Programme de test fourni par l'enonce (section 7), recopie tel quel. */
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

int svd(int m, int n, const double complex *A, int lda,
        double *s,
        double complex *U, int ldu,
        double complex *V, int ldv);

/* Nombre aleatoire uniforme dans [-1, 1]. */
static double aleatoire(void)
{
    return 2.0 * rand() / RAND_MAX - 1.0;
}

/* ||Q^* Q - I||_F pour Q de taille l x p, stockee par colonnes. */
static double ecartOrthonormal(int l, int p, const double complex *Q, int ldq)
{
    double e2 = 0.0;
    for (int j = 0; j < p; ++j)
        for (int k = 0; k < p; ++k) {
            double complex g = (j == k) ? -1.0 : 0.0;
            for (int i = 0; i < l; ++i)
                g += conj(Q[i + (size_t)j * ldq]) * Q[i + (size_t)k * ldq];
            e2 += creal(g * conj(g));
        }
    return sqrt(e2);
}

int main(int argc, char *argv[])
{
    int m = argc > 2 ? atoi(argv[1]) : 0, n = argc > 2 ? atoi(argv[2]) : 0;
    if (m < 1 || n < 1) {
        fprintf(stderr, "Usage : %s m n [graine], avec m, n >= 1\n", argv[0]);
        return EXIT_FAILURE;
    }
    srand(argc > 3 ? (unsigned)atoi(argv[3]) : 1170u);
    int p = m < n ? m : n, statut = EXIT_FAILURE;
    double complex *A = malloc((size_t)m * n * sizeof *A);
    double complex *U = malloc((size_t)m * p * sizeof *U);
    double complex *V = malloc((size_t)n * p * sizeof *V);
    double *s = malloc((size_t)p * sizeof *s);
    if (!A || !U || !V || !s) {
        fprintf(stderr, "Allocation impossible.\n");
        goto fin;
    }
    /* 1. Matrice complexe aleatoire, stockee par colonnes (lda = m). */
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i)
            A[i + (size_t)j * m] = aleatoire() + I * aleatoire();
    /* 2. Calcul de la SVD. */
    clock_t debut = clock();
    if (svd(m, n, A, m, s, U, m, V, n) != 0) {
        fprintf(stderr, "Echec du calcul de la SVD.\n");
        goto fin;
    }
    double temps = (double)(clock() - debut) / CLOCKS_PER_SEC;
    /* 3. Residu relatif ||A - U S V^*||_F / ||A||_F. */
    double r2 = 0.0, a2 = 0.0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) {
            double complex usv = 0.0;
            for (int k = 0; k < p; ++k)
                usv += U[i + (size_t)k * m] * s[k] * conj(V[j + (size_t)k * n]);
            double complex aij = A[i + (size_t)j * m], r = aij - usv;
            r2 += creal(r * conj(r));
            a2 += creal(aij * conj(aij));
        }
    /* 4. Valeurs singulieres positives et decroissantes. */
    int ordonnees = 1;
    for (int k = 0; k < p; ++k)
        if (s[k] < 0.0 || (k > 0 && s[k] > s[k - 1])) ordonnees = 0;
    printf("m = %d, n = %d, temps = %.3f s\n", m, n, temps);
    printf("sigma_1 = %.6e, sigma_%d = %.6e\n", s[0], p, s[p - 1]);
    printf("||A - U S V^*||_F / ||A||_F = %.2e\n", sqrt(r2 / a2));
    printf("||U^* U - I||_F = %.2e\n", ecartOrthonormal(m, p, U, m));
    printf("||V^* V - I||_F = %.2e\n", ecartOrthonormal(n, p, V, n));
    printf("valeurs singulieres ordonnees : %s\n", ordonnees ? "oui" : "non");
    statut = EXIT_SUCCESS;
fin:
    free(A); free(U); free(V); free(s);
    return statut;
}
