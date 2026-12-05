/* clock_gettime (0chrono.h) si l'on compile en -std=c99 strict sous Linux. */
#if defined(__linux__) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L
#endif

#include <complex.h>
#include <stdlib.h>
#include "svd.h"
#include "0chrono.h"
#include "1householder.h"
#include "2bidiagReelle.h"
#include "3qrBidiagonale.h"

/*
 * Fonction principale : algorithme de Golub-Kahan-Reinsch (enonce, section 3.2).
 *
 *   etape 1  A = Q_B B P_B^*                        (1householder.c)
 *   etape 2  B = D_L Btilde D_R^*, Btilde reelle    (2bidiagReelle.c)
 *   etape 3  Btilde = U_B Sigma V_B^T               (3qrBidiagonale.c)
 *   etape 4  signes, tri, U = Q_B D_L U_B, V = P_B D_R V_B   (ici)
 *
 * Si m < n, on applique l'algorithme a A^* = V Sigma U^* (n x m, n > m) et on
 * echange les roles de U et V : il suffit d'echanger les pointeurs de sortie.
 */

/* Nombre maximal de pas de Golub-Kahan par valeur singuliere. On en observe
 * environ 2 en moyenne (section 4 du rapport) : 30 laisse une large marge. */
#define PAS_MAX_PAR_VALEUR 30

StatsSVD statsSVD;

void lireStatsSVD(double temps[4], int compteurs[2])
{
    temps[0] = statsSVD.tempsBidiag;
    temps[1] = statsSVD.tempsReelle;
    temps[2] = statsSVD.tempsQR;
    temps[3] = statsSVD.tempsAssemblage;
    compteurs[0] = statsSVD.nbPas;
    compteurs[1] = statsSVD.nbDiagNulle;
}

static void echangerColonnes(int n, double *X, int i, int j)
{
    if (X == NULL) return;
    double *xi = X + (size_t)i * n, *xj = X + (size_t)j * n;
    for (int k = 0; k < n; ++k) {
        double t = xi[k];
        xi[k] = xj[k];
        xj[k] = t;
    }
}

/*
 * Etape 4 (debut) : sigma_k = |d_k|, et si d_k < 0 on change le signe de la
 * colonne k de V_B. Puis tri decroissant par selection : au plus n - 1
 * echanges de colonnes de U_B et V_B (reelles, n x n), moins couteux que
 * de permuter les colonnes complexes de U (m x n) et V.
 */
static void signesEtTri(int n, double *d, double *UB, double *VB)
{
    for (int k = 0; k < n; ++k) {
        if (d[k] < 0.0) {
            d[k] = -d[k];
            if (VB != NULL)
                for (int i = 0; i < n; ++i) VB[i + (size_t)k * n] = -VB[i + (size_t)k * n];
        }
    }
    for (int k = 0; k + 1 < n; ++k) {
        int kmax = k;
        for (int j = k + 1; j < n; ++j)
            if (d[j] > d[kmax]) kmax = j;
        if (kmax != k) {
            double t = d[k];
            d[k] = d[kmax];
            d[kmax] = t;
            echangerColonnes(n, UB, k, kmax);
            echangerColonnes(n, VB, k, kmax);
        }
    }
}

static double *identite(int n)
{
    double *X = calloc((size_t)n * n, sizeof *X);
    if (X != NULL)
        for (int k = 0; k < n; ++k) X[k + (size_t)k * n] = 1.0;
    return X;
}

int svd(int m, int n, const double complex *A, int lda,
        double *s,
        double complex *U, int ldu,
        double complex *V, int ldv)
{
    if (m < 1 || n < 1 || A == NULL || s == NULL || lda < m) return -1;
    if (U != NULL && ldu < m) return -1;
    if (V != NULL && ldv < n) return -1;

    double t0 = chrono();
    statsSVD = (StatsSVD){0};

    /* Cas m < n : on travaille sur A^*, les sorties sont echangees. */
    const int transpose = (m < n);
    const int mm = transpose ? n : m, nn = transpose ? m : n;   /* mm >= nn */
    double complex *Uc = transpose ? V : U;
    double complex *Vc = transpose ? U : V;
    const int lduc = transpose ? ldv : ldu, ldvc = transpose ? ldu : ldv;

    /* Variante section 3.2 : QR prealable si mm >= 2 * nn. */
    const int qrPrealable = (mm >= 2 * nn);

    /* Toutes les allocations, une seule fois. */
    double complex *W = malloc((size_t)mm * nn * sizeof *W);       /* copie de travail */
    double complex *tampon = malloc((size_t)mm * sizeof *tampon);
    double complex *w1G = malloc((size_t)nn * sizeof *w1G);
    double complex *w1D = malloc((size_t)nn * sizeof *w1D);
    double complex *pi = malloc((size_t)nn * sizeof *pi);
    double complex *chi = malloc((size_t)nn * sizeof *chi);
    double *betaG = malloc((size_t)nn * sizeof *betaG);
    double *betaD = malloc((size_t)nn * sizeof *betaD);
    double *d = malloc((size_t)nn * sizeof *d);
    double *e = malloc((size_t)nn * sizeof *e);
    double *UB = (Uc != NULL) ? identite(nn) : NULL;   /* rien si U n'est pas demande */
    double *VB = (Vc != NULL) ? identite(nn) : NULL;
    double complex *R = qrPrealable ? calloc((size_t)nn * nn, sizeof *R) : NULL;
    double complex *w1Q = qrPrealable ? malloc((size_t)nn * sizeof *w1Q) : NULL;
    double *betaQ = qrPrealable ? malloc((size_t)nn * sizeof *betaQ) : NULL;
    int statut = 2;
    if (!W || !tampon || !w1G || !w1D || !pi || !chi || !betaG || !betaD || !d || !e
        || (Uc != NULL && !UB) || (Vc != NULL && !VB)
        || (qrPrealable && (!R || !w1Q || !betaQ)))
        goto fin;

    /* Recherche du module maximal pour eviter tout overflow/underflow IEEE-754. */
    double amax = 0.0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) {
            double a = cabs(A[i + (size_t)j * lda]);
            if (a > amax) amax = a;
        }
    const double echelle = (amax > 0.0) ? amax : 1.0;
    const double invEchelle = 1.0 / echelle;

    /* Copie mise a l'echelle de A (ou de A^*) dans W : A n'est pas modifiee. */
    if (!transpose) {
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < m; ++i)
                W[i + (size_t)j * mm] = A[i + (size_t)j * lda] * invEchelle;
    } else {
        for (int j = 0; j < n; ++j)          /* W[j, i] = conj(A[i, j]) */
            for (int i = 0; i < m; ++i)
                W[j + (size_t)i * mm] = conj(A[i + (size_t)j * lda]) * invEchelle;
    }

    /* Etape 1 : bidiagonalisation directe ou QR prealable + bidiag(R). */
    const double complex *supportB = W;
    int ldSupport = mm;
    if (qrPrealable) {
        factoriserQR(mm, nn, W, w1Q, betaQ);
        for (int j = 0; j < nn; ++j)
            for (int i = 0; i <= j; ++i)
                R[i + (size_t)j * nn] = W[i + (size_t)j * mm];
        bidiagonaliser(nn, nn, R, w1G, betaG, w1D, betaD, tampon);
        supportB = R;
        ldSupport = nn;
    } else {
        bidiagonaliser(mm, nn, W, w1G, betaG, w1D, betaD, tampon);
    }
    double t1 = chrono();

    /* Etape 2 */
    rendreReelle(ldSupport, nn, supportB, d, e, pi, chi);
    double t2 = chrono();

    /* Etape 3 */
    if (qrBidiagonale(nn, d, e, UB, VB, PAS_MAX_PAR_VALEUR * nn,
                      &statsSVD.nbPas, &statsSVD.nbDiagNulle) != 0) {
        statut = 1;
        goto fin;
    }
    double t3 = chrono();

    /* Etape 4 : signes, ordre, remise a l'echelle et assemblage. */
    signesEtTri(nn, d, UB, VB);
    for (int k = 0; k < nn; ++k) s[k] = d[k] * echelle;

    if (Uc != NULL) {
        /* U = H_0 ... H_{n-1} [D_L U_B ; 0] */
        for (int j = 0; j < nn; ++j) {
            double complex *u = Uc + (size_t)j * lduc;
            for (int i = 0; i < nn; ++i) u[i] = pi[i] * UB[i + (size_t)j * nn];
            for (int i = nn; i < mm; ++i) u[i] = 0.0;
        }
        if (qrPrealable) {
            /* Uc <- Q_1 [ (Q_B D_L U_B) ; 0 ] */
            appliquerQB(nn, nn, R, w1G, betaG, Uc, lduc, nn);
            appliquerQB(mm, nn, W, w1Q, betaQ, Uc, lduc, nn);
        } else {
            appliquerQB(mm, nn, W, w1G, betaG, Uc, lduc, nn);
        }
    }
    if (Vc != NULL) {
        /* V = G_0 ... G_{n-3} D_R V_B */
        for (int j = 0; j < nn; ++j) {
            double complex *v = Vc + (size_t)j * ldvc;
            for (int i = 0; i < nn; ++i) v[i] = chi[i] * VB[i + (size_t)j * nn];
        }
        appliquerPB(ldSupport, nn, supportB, w1D, betaD, Vc, ldvc, nn, tampon);
    }
    double t4 = chrono();

    statsSVD.tempsBidiag = t1 - t0;
    statsSVD.tempsReelle = t2 - t1;
    statsSVD.tempsQR = t3 - t2;
    statsSVD.tempsAssemblage = t4 - t3;
    statut = 0;

fin:
    free(W); free(tampon); free(w1G); free(w1D); free(pi); free(chi);
    free(betaG); free(betaD); free(d); free(e); free(UB); free(VB);
    free(R); free(w1Q); free(betaQ);
    return statut;
}