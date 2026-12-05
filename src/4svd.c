/* clock_gettime (0chrono.h) si l'on compile en -std=c99 strict sous Linux. */
#if defined(__linux__) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L
#endif

#include <stdlib.h>
#include "svd.h"
#include "0chrono.h"
#include "1householder.h"
#include "2bidiagReelle.h"
#include "3qrBidiagonale.h"

/*
 * Fonction principale : algorithme de Golub-Kahan-Reinsch (enonce, section 3.2).
 *
 *   etape 1  A = Q_B B P_B^*                (1householder.c)
 *   etape 2  B = D_L Btilde D_R^*, Btilde reelle   (2bidiagReelle.c)
 *   etape 3  Btilde = U_B Sigma V_B^T        (3qrBidiagonale.c)
 *   etape 4  signes, tri, U = Q_B D_L U_B, V = P_B D_R V_B   (ici)
 *
 * Si m < n, on applique l'algorithme a A^* = V Sigma U^* (n x m, n > m) et on
 * echange les roles de U et V : il suffit d'echanger les pointeurs de sortie.
 *
 * Si m >> n (seuils plus bas), on factorise d'abord A = Q R (Householder),
 * on calcule la SVD de R = U_R Sigma V^* (n x n) et U = Q [U_R ; 0]
 * (enonce, variantes facultatives). Couts, valeurs seules (en flops) :
 *   directement           4 m n^2 - 4 n^3 / 3
 *   QR puis R             2 m n^2 - 2 n^3 / 3 + 8 n^3 / 3 = 2 m n^2 + 2 n^3,
 * plus avantageux des que m > 5 n / 3 en theorie. Avec U, il faut en plus
 * appliquer Q a U_R (O(m n^2) operations de plus), le gain
 * apparait donc plus tard. Seuils mesures (bench, matrices complexes
 * aleatoires, n = 500) : valeurs seules, gain des m = 2 n (x 1,3 a m = 4 n,
 * x 1,8 a m = 20 n) ; avec U, gain a partir de m = 3 n environ.
 */

/* Nombre maximal de pas de Golub-Kahan : PAS_MAX_PAR_VALEUR * n au total
 * (en moyenne par valeur singuliere). On en observe environ 1,5 par valeur
 * singuliere (section 4 du rapport) : 30 laisse une large marge. */
#define PAS_MAX_PAR_VALEUR 30

/* QR prealable si m >= SEUIL_QR_VALEURS * n (U non demande) ou
 * m >= SEUIL_QR_VECTEURS * n (U demande). */
#ifndef SEUIL_QR_VALEURS
#define SEUIL_QR_VALEURS 2.0
#endif
#ifndef SEUIL_QR_VECTEURS
#define SEUIL_QR_VECTEURS 3.0
#endif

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

/*
 * Etapes 1 a 4 sur W (mm x nn, mm >= nn, ldw = mm), qui est ecrasee.
 * Uc (mm x nn) et Vc (nn x nn) peuvent valoir NULL. t0 : debut du chrono.
 */
static int golubKahanReinsch(int mm, int nn, double complex *W, double *s,
                             double complex *Uc, int lduc,
                             double complex *Vc, int ldvc, double t0)
{
    /* Toutes les allocations, une seule fois. */
    size_t tailleTampon = (size_t)TAILLE_BLOC * nn > (size_t)mm ? (size_t)TAILLE_BLOC * nn : (size_t)mm;
    double complex *tampon = malloc(tailleTampon * sizeof *tampon);double complex *w1G = malloc((size_t)nn * sizeof *w1G);
    double complex *w1D = malloc((size_t)nn * sizeof *w1D);
    double complex *pi = malloc((size_t)nn * sizeof *pi);
    double complex *chi = malloc((size_t)nn * sizeof *chi);
    double *betaG = malloc((size_t)nn * sizeof *betaG);
    double *betaD = malloc((size_t)nn * sizeof *betaD);
    double *d = malloc((size_t)nn * sizeof *d);
    double *e = malloc((size_t)nn * sizeof *e);
    double *UB = (Uc != NULL) ? identite(nn) : NULL;   /* rien si U n'est pas demande */
    double *VB = (Vc != NULL) ? identite(nn) : NULL;
    int statut = 2;
    if (!tampon || !w1G || !w1D || !pi || !chi || !betaG || !betaD || !d || !e
        || (Uc != NULL && !UB) || (Vc != NULL && !VB))
        goto fin;

    /* Etape 1 */
    bidiagonaliser(mm, nn, W, w1G, betaG, w1D, betaD, tampon);
    double t1 = chrono();

    /* Etape 2 */
    rendreReelle(mm, nn, W, d, e, pi, chi);
    double t2 = chrono();

    /* Etape 3 */
    if (qrBidiagonale(nn, d, e, UB, VB, PAS_MAX_PAR_VALEUR * nn,
                      &statsSVD.nbPas, &statsSVD.nbDiagNulle) != 0) {
        statut = 1;
        goto fin;
    }
    double t3 = chrono();

    /* Etape 4 : signes, ordre et assemblage. */
    signesEtTri(nn, d, UB, VB);
    for (int k = 0; k < nn; ++k) s[k] = d[k];

    if (Uc != NULL) {
        /* U = H_0 ... H_{n-1} [D_L U_B ; 0] */
        for (int j = 0; j < nn; ++j) {
            double complex *u = Uc + (size_t)j * lduc;
            for (int i = 0; i < nn; ++i) u[i] = pi[i] * UB[i + (size_t)j * nn];
            for (int i = nn; i < mm; ++i) u[i] = 0.0;
        }
        appliquerQB(mm, nn, W, w1G, betaG, Uc, lduc, nn);
    }
    if (Vc != NULL) {
        /* V = G_0 ... G_{n-3} D_R V_B */
        for (int j = 0; j < nn; ++j) {
            double complex *v = Vc + (size_t)j * ldvc;
            for (int i = 0; i < nn; ++i) v[i] = chi[i] * VB[i + (size_t)j * nn];
        }
        appliquerPB(mm, nn, W, w1D, betaD, Vc, ldvc, nn, tampon);
    }
    double t4 = chrono();

    statsSVD.tempsBidiag = t1 - t0;
    statsSVD.tempsReelle = t2 - t1;
    statsSVD.tempsQR = t3 - t2;
    statsSVD.tempsAssemblage = t4 - t3;
    statut = 0;

fin:
    free(tampon); free(w1G); free(w1D); free(pi); free(chi);
    free(betaG); free(betaD); free(d); free(e); free(UB); free(VB);
    return statut;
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

    /* Copie de A (ou de A^*) : A n'est pas modifiee. */
    double complex *W = malloc((size_t)mm * nn * sizeof *W);
    if (W == NULL) return 2;
    if (!transpose) {
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < m; ++i)
                W[i + (size_t)j * mm] = A[i + (size_t)j * lda];
    } else {
        for (int j = 0; j < n; ++j)          /* W[j, i] = conj(A[i, j]) */
            for (int i = 0; i < m; ++i)
                W[j + (size_t)i * mm] = conj(A[i + (size_t)j * lda]);
    }

    int statut;
    const double seuilQR = (Uc == NULL) ? SEUIL_QR_VALEURS : SEUIL_QR_VECTEURS;
    if (nn > 1 && mm >= seuilQR * nn) {
        /* m >> n : A = Q R, SVD de R (n x n), U = Q [U_R ; 0]. */
        double complex *w1Q = malloc((size_t)nn * sizeof *w1Q);
        double *betaQ = malloc((size_t)nn * sizeof *betaQ);
        double complex *R = calloc((size_t)nn * nn, sizeof *R);
        statut = 2;
        if (w1Q && betaQ && R) {
            factoriserQR(mm, nn, W, w1Q, betaQ);
            for (int j = 0; j < nn; ++j)
                for (int i = 0; i <= j; ++i) R[i + (size_t)j * nn] = W[i + (size_t)j * mm];
            /* U_R est ecrite dans les nn premieres lignes de Uc. */
            statut = golubKahanReinsch(nn, nn, R, s, Uc, lduc, Vc, ldvc, t0);
            if (statut == 0 && Uc != NULL) {
                double tA = chrono();
                for (int j = 0; j < nn; ++j)
                    for (int i = nn; i < mm; ++i) Uc[i + (size_t)j * lduc] = 0.0;
                appliquerQB(mm, nn, W, w1Q, betaQ, Uc, lduc, nn);
                statsSVD.tempsAssemblage += chrono() - tA;
            }
        }
        free(w1Q); free(betaQ); free(R);
    } else {
        statut = golubKahanReinsch(mm, nn, W, s, Uc, lduc, Vc, ldvc, t0);
    }
    free(W);
    return statut;
}
