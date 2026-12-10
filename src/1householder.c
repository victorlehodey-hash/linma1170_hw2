#include <math.h>
#include <stddef.h>
#include "1householder.h"

/*
 * Etape 1 de l'enonce (section 3.2) : bidiagonalisation de Householder.
 *
 * Sources : CM "Eigenvalues", slides 49-55 (reflecteur, choix du signe,
 * application sans former H, reduction tridiagonale) ; APE QR (Householder) ;
 * enonce, etape 1 (reflecteur complexe alpha = -e^{i arg x1} ||x||).
 *
 * Les reflecteurs ne sont jamais formes : HX = X - w (beta w^* X), en
 * O(longueur x nombre de colonnes) operations. Tous les acces internes se
 * font le long des colonnes (stockage par colonnes).
 *
 * Efficacite (section 4, performances) :
 *  - les boucles internes travaillent sur les parties reelle et imaginaire
 *    (un double complex est un tableau de deux double, C99 6.2.5) : le produit
 *    complexe C99 contient des tests NaN/inf qui empechent la vectorisation ;
 *  - bidiagonalisation : la seconde passe du reflecteur a droite G_k et le
 *    reflecteur a gauche H_{k+1} sont appliques dans la meme passe, colonne
 *    par colonne : 2 parcours de la sous-matrice restante par pas au lieu de 3 ;
 *  - assemblage : les reflecteurs sont appliques par blocs de TAILLE_BLOC a
 *    chaque colonne de X tant qu'elle est dans le cache, au lieu de parcourir
 *    toute la matrice X pour chaque reflecteur. Les operations effectuees sur
 *    chaque colonne sont exactement les memes, dans le meme ordre.
 */

/* s = sum_i conj(w_i) x_i, i = 0..l-1 (deux accumulateurs : moins de
 * dependances entre iterations). w et x : l complexes contigus. */
static inline void produitConj(int l, const double *restrict w,
                               const double *restrict x, double *sr, double *si)
{
    double r0 = 0.0, i0 = 0.0, r1 = 0.0, i1 = 0.0;
    int i = 0;
    for (; i + 1 < l; i += 2) {
        const double *a = w + 2 * i, *b = x + 2 * i;
        r0 += a[0] * b[0] + a[1] * b[1];
        i0 += a[0] * b[1] - a[1] * b[0];
        r1 += a[2] * b[2] + a[3] * b[3];
        i1 += a[2] * b[3] - a[3] * b[2];
    }
    if (i < l) {
        const double *a = w + 2 * i, *b = x + 2 * i;
        r0 += a[0] * b[0] + a[1] * b[1];
        i0 += a[0] * b[1] - a[1] * b[0];
    }
    *sr = r0 + r1;
    *si = i0 + i1;
}

/* x <- x - a w, a = ar + i ai, w et x : l complexes contigus. */
static inline void axpyMoins(int l, double ar, double ai,
                             const double *restrict w, double *restrict x)
{
    for (int i = 0; i < l; ++i) {
        double wr = w[2 * i], wi = w[2 * i + 1];
        x[2 * i]     -= ar * wr - ai * wi;
        x[2 * i + 1] -= ar * wi + ai * wr;
    }
}

/*
 * x <- (I - beta w w^*) x pour un vecteur x de longueur l (contigu),
 * w = (w0, wq[1], ..., wq[l-1]) (wq[0] n'est pas lu).
 */
static inline void reflechirVecteur(int l, double complex w0, const double complex *wq,
                                    double beta, double complex *x)
{
    double sr, si;
    produitConj(l - 1, (const double *)(wq + 1), (const double *)(x + 1), &sr, &si);
    double complex s = beta * (conj(w0) * x[0] + (sr + I * si));   /* beta w^* x */
    x[0] -= w0 * s;
    axpyMoins(l - 1, creal(s), cimag(s), (const double *)(wq + 1), (double *)(x + 1));
}

/*
 * Reflecteur complexe pour x = (x_0, x_1, ..., x_{l-1}), ou x_i = x[i*pas].
 *
 * alpha = -e^{i arg x_0} ||x|| et w = x - alpha e_1. Avec x_0 = e^{i theta} |x_0| :
 *     w_0 = e^{i theta} (|x_0| + ||x||)                (pas d'annulation)
 *     w^* w = 2 ||x|| (||x|| + |x_0|).
 * On normalise w par w_0 (comme LAPACK) : v = w / w_0, v_0 = 1, et
 *     beta = 2 |w_0|^2 / (w^* w) = 1 + |x_0| / ||x||   (entre 1 et 2),
 * ce qui evite tout debordement de beta. La queue de x est remplacee par
 * celle de v : x_i <- x_i e^{-i theta} / (|x_0| + ||x||), de module <= 1.
 *
 * ||x|| est calcule avec mise a l'echelle (comme dznrm2 de BLAS) : pas de
 * debordement ni de perte vers zero de la somme des carres, meme pour des
 * coefficients de l'ordre de 1e+-200.
 *
 * Si la queue de x est nulle, x est deja de la forme voulue : on prend H = I
 * (beta = 0) et alpha = x_0, la phase sera absorbee a l'etape 2.
 */
static double complex reflecteur(int l, double complex *x, int pas,
                                 double complex *w0, double *beta)
{
    double echelle = 0.0;
    for (int i = 1; i < l; ++i) {
        double complex z = x[(size_t)i * pas];
        echelle = fmax(echelle, fmax(fabs(creal(z)), fabs(cimag(z))));
    }
    double complex x0 = x[0];
    if (echelle == 0.0) {
        *w0 = 0.0;
        *beta = 0.0;
        return x0;
    }
    echelle = fmax(echelle, fmax(fabs(creal(x0)), fabs(cimag(x0))));
    double somme = 0.0;
    for (int i = 0; i < l; ++i) {
        double complex z = x[(size_t)i * pas];
        double re = creal(z) / echelle, im = cimag(z) / echelle;
        somme += re * re + im * im;
    }
    double nx = echelle * sqrt(somme);
    double a0 = cabs(x0);
    double complex phase = (a0 == 0.0) ? 1.0 : x0 / a0;  /* arg x_0 = 0 si x_0 = 0 */
    double pr = creal(phase), pim = cimag(phase), den = a0 + nx;
    for (int i = 1; i < l; ++i) {                        /* queue de v = queue de w / w_0 */
        double complex z = x[(size_t)i * pas];
        double re = creal(z), im = cimag(z);
        x[(size_t)i * pas] = ((re * pr + im * pim) + I * (im * pr - re * pim)) / den;
    }
    *w0 = 1.0;
    *beta = 1.0 + a0 / nx;
    return -phase * nx;
}

/* X <- (I - beta w w^*) X, X de l lignes et nc colonnes (ldx). */
static void appliquerGauche(int l, int nc, double complex w0,
                            const double complex *wq, double beta,
                            double complex *X, int ldx)
{
    if (beta == 0.0) return;
    for (int j = 0; j < nc; ++j)
        reflechirVecteur(l, w0, wq, beta, X + (size_t)j * ldx);
}

void bidiagonaliser(int m, int n, double complex *W,
                    double complex *w1G, double *betaG,
                    double complex *w1D, double *betaD,
                    double complex *tampon)
{
    int gaucheFait = 0;        /* H_k deja calcule et applique au pas precedent ? */
    for (int k = 0; k < n; ++k) {
        double complex *col = W + (size_t)k * m + k;              /* &W[k, k] */

        /* H_k annule W[k+1:m, k] (colonne k sous la diagonale). */
        if (!gaucheFait) {
            double complex alpha = reflecteur(m - k, col, 1, &w1G[k], &betaG[k]);
            appliquerGauche(m - k, n - k - 1, w1G[k], col, betaG[k], col + m, m);
            col[0] = alpha;                                       /* d_k */
        }
        gaucheFait = 0;

        /* G_k annule W[k, k+2:n] (ligne k au-dela de la surdiagonale). */
        if (k + 2 >= n) {
            w1D[k] = 0.0;
            betaD[k] = 0.0;
            continue;
        }
        double complex *lig = W + (size_t)(k + 1) * m + k;        /* &W[k, k+1], pas m */
        int l = n - k - 1, nr = m - k - 1;
        /* On construit G pour le vecteur conjugue r̄ (enonce, etape 1) :
         * r^T G = (G r̄)^* = conj(alpha) e_1^T. */
        for (int j = 0; j < l; ++j) lig[(size_t)j * m] = conj(lig[(size_t)j * m]);
        double complex alpha = reflecteur(l, lig, m, &w1D[k], &betaD[k]);
        lig[0] = conj(alpha);                                     /* e_k */
        double b = betaD[k];
        double complex *Y = lig + 1;                              /* W[k+1:m, k+1:n] */

        /* Y <- Y (I - b v v^*) : passe 1, t = Y v. */
        double *t = (double *)tampon;                             /* t : nr complexes */
        if (b != 0.0) {
            double complex v0 = w1D[k];
            for (int i = 0; i < nr; ++i) tampon[i] = Y[i] * v0;
            for (int j = 1; j < l; ++j) {
                double complex vj = lig[(size_t)j * m];
                axpyMoins(nr, -creal(vj), -cimag(vj),
                          (const double *)(Y + (size_t)j * m), t);   /* t += y_j v_j */
            }
        }

        /* Passe 2 : y_j <- y_j - b t conj(v_j), puis, des que la colonne k+1
         * (j = 0) est a jour, H_{k+1} est calcule et applique aux colonnes
         * suivantes dans la meme passe. */
        for (int j = 0; j < l; ++j) {
            double complex *y = Y + (size_t)j * m;
            if (b != 0.0) {
                double complex cj = b * conj(j == 0 ? w1D[k] : lig[(size_t)j * m]);
                axpyMoins(nr, creal(cj), cimag(cj), t, (double *)y);
            }
            if (j == 0) {
                /* y[0] n'est plus lu ensuite (reflechirVecteur ne lit pas wq[0]). */
                y[0] = reflecteur(nr, y, 1, &w1G[k + 1], &betaG[k + 1]);   /* d_{k+1} */
            } else if (betaG[k + 1] != 0.0) {
                reflechirVecteur(nr, w1G[k + 1], Y, betaG[k + 1], y);
            }
        }
        gaucheFait = 1;
    }
}

void appliquerQB(int m, int n, const double complex *W,
                 const double complex *w1G, const double *betaG,
                 double complex *X, int ldx, int nc)
{
    /* Du dernier reflecteur au premier : H_k n'agit que sur les lignes k..m-1.
     * Par blocs : pour chaque colonne x de X, on applique H_kfin, ..., H_kdeb
     * pendant que x est dans le cache. */
    for (int kfin = n - 1; kfin >= 0; kfin -= TAILLE_BLOC) {
        int kdeb = kfin - TAILLE_BLOC + 1 < 0 ? 0 : kfin - TAILLE_BLOC + 1;
        /* Colonnes de X independantes : paralleles si compile avec OMP=1. */
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < nc; ++j) {
            double complex *x = X + (size_t)j * ldx;
            for (int k = kfin; k >= kdeb; --k)
                if (betaG[k] != 0.0)
                    reflechirVecteur(m - k, w1G[k], W + (size_t)k * m + k, betaG[k], x + k);
        }
    }
}

void appliquerPB(int m, int n, const double complex *W,
                 const double complex *w1D, const double *betaD,
                 double complex *X, int ldx, int nc, double complex *tampon)
{
    /* G_k n'agit que sur les lignes k+1..n-1 ; G_k est hermitienne. La queue
     * de v est rangee dans la ligne k de W : on recopie les queues d'un bloc
     * dans tampon (TAILLE_BLOC x n) pour travailler sur des vecteurs contigus. */
    for (int kfin = n - 3; kfin >= 0; kfin -= TAILLE_BLOC) {
        int kdeb = kfin - TAILLE_BLOC + 1 < 0 ? 0 : kfin - TAILLE_BLOC + 1;
        for (int k = kfin; k >= kdeb; --k) {
            double complex *v = tampon + (size_t)(kfin - k) * n;
            int l = n - k - 1;
            for (int j = 1; j < l; ++j) v[j] = W[k + (size_t)(k + 1 + j) * m];
        }
        /* Colonnes de X independantes : paralleles si compile avec OMP=1. */
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < nc; ++j) {
            double complex *x = X + (size_t)j * ldx;
            for (int k = kfin; k >= kdeb; --k)
                if (betaD[k] != 0.0)
                    reflechirVecteur(n - k - 1, w1D[k], tampon + (size_t)(kfin - k) * n,
                                     betaD[k], x + k + 1);
        }
    }
}

void factoriserQR(int m, int n, double complex *W, double complex *w1, double *beta)
{
    for (int k = 0; k < n; ++k) {
        double complex *col = W + (size_t)k * m + k;              /* &W[k, k] */
        double complex alpha = reflecteur(m - k, col, 1, &w1[k], &beta[k]);
        appliquerGauche(m - k, n - k - 1, w1[k], col, beta[k], col + m, m);
        col[0] = alpha;                                           /* r_kk */
    }
}
