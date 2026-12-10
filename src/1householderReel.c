#include <math.h>
#include <stddef.h>
#include "1householder.h"       /* TAILLE_BLOC */
#include "1householderReel.h"

/*
 * Etape 1 en arithmetique reelle : meme algorithme que 1householder.c, ou
 * les conjugues disparaissent et la phase e^{i arg x_0} devient le signe de x_0.
 * Memes optimisations : passe fusionnee G_k / H_{k+1} et assemblage par
 * blocs de TAILLE_BLOC reflecteurs (et OpenMP si compile avec OMP=1).
 */

/* s = w^T x (deux accumulateurs). */
static inline double produitScalaire(int l, const double *restrict w, const double *restrict x)
{
    double s0 = 0.0, s1 = 0.0;
    int i = 0;
    for (; i + 1 < l; i += 2) {
        s0 += w[i] * x[i];
        s1 += w[i + 1] * x[i + 1];
    }
    if (i < l) s0 += w[i] * x[i];
    return s0 + s1;
}

/* x <- x - a w. */
static inline void axpyMoinsReel(int l, double a, const double *restrict w, double *restrict x)
{
    for (int i = 0; i < l; ++i) x[i] -= a * w[i];
}

/* x <- (I - beta w w^T) x, w = (w0, wq[1], ..., wq[l-1]) (wq[0] n'est pas lu). */
static inline void reflechirVecteurReel(int l, double w0, const double *wq,
                                        double beta, double *x)
{
    double s = beta * (w0 * x[0] + produitScalaire(l - 1, wq + 1, x + 1));
    x[0] -= w0 * s;
    axpyMoinsReel(l - 1, s, wq + 1, x + 1);
}

/*
 * Reflecteur reel pour x_i = x[i*pas], i = 0..l-1 : alpha = -signe(x_0) ||x||,
 * v = w / w_0 (v_0 = 1), beta = 1 + |x_0| / ||x||. Meme raisonnement que
 * reflecteur() dans 1householder.c, avec e^{i theta} = signe(x_0).
 */
static double reflecteurReel(int l, double *x, int pas, double *w0, double *beta)
{
    double echelle = 0.0;
    for (int i = 1; i < l; ++i) echelle = fmax(echelle, fabs(x[(size_t)i * pas]));
    double x0 = x[0];
    if (echelle == 0.0) {
        *w0 = 0.0;
        *beta = 0.0;
        return x0;
    }
    echelle = fmax(echelle, fabs(x0));
    double somme = 0.0;
    for (int i = 0; i < l; ++i) {
        double r = x[(size_t)i * pas] / echelle;
        somme += r * r;
    }
    double nx = echelle * sqrt(somme);
    double a0 = fabs(x0);
    double signe = (x0 < 0.0) ? -1.0 : 1.0;      /* arg x_0 = 0 si x_0 = 0 */
    double facteur = signe / (a0 + nx);
    for (int i = 1; i < l; ++i) x[(size_t)i * pas] *= facteur;
    *w0 = 1.0;
    *beta = 1.0 + a0 / nx;
    return -signe * nx;
}

/* X <- (I - beta w w^T) X, X de l lignes et nc colonnes (ldx). */
static void appliquerGaucheReel(int l, int nc, double w0, const double *wq, double beta,
                                double *X, int ldx)
{
    if (beta == 0.0) return;
    for (int j = 0; j < nc; ++j)
        reflechirVecteurReel(l, w0, wq, beta, X + (size_t)j * ldx);
}

void bidiagonaliserReel(int m, int n, double *W,
                        double *w1G, double *betaG,
                        double *w1D, double *betaD,
                        double *tampon)
{
    int gaucheFait = 0;
    for (int k = 0; k < n; ++k) {
        double *col = W + (size_t)k * m + k;                      /* &W[k, k] */

        /* H_k annule W[k+1:m, k]. */
        if (!gaucheFait) {
            double alpha = reflecteurReel(m - k, col, 1, &w1G[k], &betaG[k]);
            appliquerGaucheReel(m - k, n - k - 1, w1G[k], col, betaG[k], col + m, m);
            col[0] = alpha;                                       /* d_k */
        }
        gaucheFait = 0;

        /* G_k annule W[k, k+2:n]. Pour un vecteur reel, r^T G = alpha e_1^T. */
        if (k + 2 >= n) {
            w1D[k] = 0.0;
            betaD[k] = 0.0;
            continue;
        }
        double *lig = W + (size_t)(k + 1) * m + k;                /* &W[k, k+1], pas m */
        int l = n - k - 1, nr = m - k - 1;
        double alpha = reflecteurReel(l, lig, m, &w1D[k], &betaD[k]);
        lig[0] = alpha;                                           /* e_k */
        double b = betaD[k];
        double *Y = lig + 1;                                      /* W[k+1:m, k+1:n] */

        /* Y <- Y (I - b v v^T) : passe 1, t = Y v. */
        double *t = tampon;
        if (b != 0.0) {
            double v0 = w1D[k];
            for (int i = 0; i < nr; ++i) t[i] = Y[i] * v0;
            for (int j = 1; j < l; ++j)
                axpyMoinsReel(nr, -lig[(size_t)j * m], Y + (size_t)j * m, t);   /* t += y_j v_j */
        }

        /* Passe 2 : y_j <- y_j - b v_j t, puis H_{k+1} dans la meme passe. */
        for (int j = 0; j < l; ++j) {
            double *y = Y + (size_t)j * m;
            if (b != 0.0)
                axpyMoinsReel(nr, b * (j == 0 ? w1D[k] : lig[(size_t)j * m]), t, y);
            if (j == 0)
                y[0] = reflecteurReel(nr, y, 1, &w1G[k + 1], &betaG[k + 1]);   /* d_{k+1} */
            else if (betaG[k + 1] != 0.0)
                reflechirVecteurReel(nr, w1G[k + 1], Y, betaG[k + 1], y);
        }
        gaucheFait = 1;
    }
}

void appliquerQBReel(int m, int n, const double *W,
                     const double *w1G, const double *betaG,
                     double *X, int ldx, int nc)
{
    for (int kfin = n - 1; kfin >= 0; kfin -= TAILLE_BLOC) {
        int kdeb = kfin - TAILLE_BLOC + 1 < 0 ? 0 : kfin - TAILLE_BLOC + 1;
        /* Colonnes de X independantes : paralleles si compile avec OMP=1. */
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < nc; ++j) {
            double *x = X + (size_t)j * ldx;
            for (int k = kfin; k >= kdeb; --k)
                if (betaG[k] != 0.0)
                    reflechirVecteurReel(m - k, w1G[k], W + (size_t)k * m + k, betaG[k], x + k);
        }
    }
}

void appliquerPBReel(int m, int n, const double *W,
                     const double *w1D, const double *betaD,
                     double *X, int ldx, int nc, double *tampon)
{
    for (int kfin = n - 3; kfin >= 0; kfin -= TAILLE_BLOC) {
        int kdeb = kfin - TAILLE_BLOC + 1 < 0 ? 0 : kfin - TAILLE_BLOC + 1;
        for (int k = kfin; k >= kdeb; --k) {
            double *v = tampon + (size_t)(kfin - k) * n;
            int l = n - k - 1;
            for (int j = 1; j < l; ++j) v[j] = W[k + (size_t)(k + 1 + j) * m];
        }
        /* Colonnes de X independantes : paralleles si compile avec OMP=1. */
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < nc; ++j) {
            double *x = X + (size_t)j * ldx;
            for (int k = kfin; k >= kdeb; --k)
                if (betaD[k] != 0.0)
                    reflechirVecteurReel(n - k - 1, w1D[k], tampon + (size_t)(kfin - k) * n,
                                         betaD[k], x + k + 1);
        }
    }
}

void factoriserQRReel(int m, int n, double *W, double *w1, double *beta)
{
    for (int k = 0; k < n; ++k) {
        double *col = W + (size_t)k * m + k;
        double alpha = reflecteurReel(m - k, col, 1, &w1[k], &beta[k]);
        appliquerGaucheReel(m - k, n - k - 1, w1[k], col, beta[k], col + m, m);
        col[0] = alpha;                                           /* r_kk */
    }
}
