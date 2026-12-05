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
 */

static inline double module2(double complex z)
{
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}

/*
 * Reflecteur complexe pour x = (x_0, x_1, ..., x_{l-1}), ou x_i = x[i*pas].
 *
 * alpha = -e^{i arg x_0} ||x|| et w = x - alpha e_1 : la queue de w est celle
 * de x (rien a copier), seule w_0 change. Avec x_0 = e^{i theta} |x_0| :
 *     w_0 = e^{i theta} (|x_0| + ||x||)                (pas d'annulation)
 *     w^* w = (|x_0| + ||x||)^2 + ||x||^2 - |x_0|^2 = 2 ||x|| (||x|| + |x_0|)
 * donc beta = 2 / (w^* w) = 1 / (||x|| (||x|| + |x_0|)).
 *
 * Si la queue de x est nulle, x est deja de la forme voulue : on prend H = I
 * (beta = 0) et alpha = x_0, la phase sera absorbee a l'etape 2.
 */
static double complex reflecteur(int l, const double complex *x, int pas,
                                 double complex *w0, double *beta)
{
    double queue2 = 0.0;
    for (int i = 1; i < l; ++i) queue2 += module2(x[(size_t)i * pas]);

    double complex x0 = x[0];
    if (queue2 == 0.0) {
        *w0 = 0.0;
        *beta = 0.0;
        return x0;
    }
    double a0 = cabs(x0);
    double nx = sqrt(a0 * a0 + queue2);
    double complex phase = (a0 == 0.0) ? 1.0 : x0 / a0;  /* arg x_0 = 0 si x_0 = 0 */
    *w0 = phase * (a0 + nx);
    *beta = 1.0 / (nx * (nx + a0));
    return -phase * nx;
}

/*
 * X <- (I - beta w w^*) X, X de l lignes et nc colonnes (ldx).
 * w = (w0, wq[1], ..., wq[l-1]), wq contigu (wq[0] n'est pas lu).
 */
static void appliquerGauche(int l, int nc, double complex w0,
                            const double complex *wq, double beta,
                            double complex *X, int ldx)
{
    if (beta == 0.0) return;
    for (int j = 0; j < nc; ++j) {
        double complex *x = X + (size_t)j * ldx;
        double complex s = conj(w0) * x[0];           /* s = w^* x */
        for (int i = 1; i < l; ++i) s += conj(wq[i]) * x[i];
        s *= beta;
        x[0] -= w0 * s;                                /* x <- x - w s */
        for (int i = 1; i < l; ++i) x[i] -= wq[i] * s;
    }
}

/*
 * Y <- Y (I - beta v v^*), Y de nr lignes et l colonnes (ldy).
 * v = (v0, vq[pas], ..., vq[(l-1)*pas]) : la queue de v est rangee dans une
 * ligne de W, d'ou le pas. On calcule t = Y v colonne par colonne, puis
 * Y <- Y - beta t v^* : deux parcours de Y par colonnes. t : nr complexes.
 */
static void appliquerDroite(int nr, int l, double complex v0,
                            const double complex *vq, int pas, double beta,
                            double complex *Y, int ldy, double complex *t)
{
    if (beta == 0.0) return;
    for (int i = 0; i < nr; ++i) t[i] = Y[i] * v0;
    for (int j = 1; j < l; ++j) {
        double complex vj = vq[(size_t)j * pas];
        const double complex *y = Y + (size_t)j * ldy;
        for (int i = 0; i < nr; ++i) t[i] += y[i] * vj;
    }
    for (int j = 0; j < l; ++j) {
        double complex vj = beta * conj(j == 0 ? v0 : vq[(size_t)j * pas]);
        double complex *y = Y + (size_t)j * ldy;
        for (int i = 0; i < nr; ++i) y[i] -= t[i] * vj;
    }
}

void bidiagonaliser(int m, int n, double complex *W,
                    double complex *w1G, double *betaG,
                    double complex *w1D, double *betaD,
                    double complex *tampon)
{
    for (int k = 0; k < n; ++k) {
        /* H_k annule W[k+1:m, k] (colonne k sous la diagonale). */
        double complex *col = W + (size_t)k * m + k;          /* &W[k, k] */
        double complex alpha = reflecteur(m - k, col, 1, &w1G[k], &betaG[k]);
        appliquerGauche(m - k, n - k - 1, w1G[k], col, betaG[k], col + m, m);
        col[0] = alpha;                                        /* d_k */

        /* G_k annule W[k, k+2:n] (ligne k au-dela de la surdiagonale). */
        if (k + 2 < n) {
            double complex *lig = W + (size_t)(k + 1) * m + k;  /* &W[k, k+1], pas m */
            int l = n - k - 1;
            /* On construit G pour le vecteur conjugue r̄ (enonce, etape 1) :
             * r^T G = (G r̄)^* = conj(alpha) e_1^T. */
            for (int j = 0; j < l; ++j) lig[(size_t)j * m] = conj(lig[(size_t)j * m]);
            alpha = reflecteur(l, lig, m, &w1D[k], &betaD[k]);
            appliquerDroite(m - k - 1, l, w1D[k], lig, m, betaD[k],
                            lig + 1, m, tampon);               /* W[k+1:m, k+1:n] */
            lig[0] = conj(alpha);                              /* e_k */
        } else {
            w1D[k] = 0.0;
            betaD[k] = 0.0;
        }
    }
}

void appliquerQB(int m, int n, const double complex *W,
                 const double complex *w1G, const double *betaG,
                 double complex *X, int ldx, int nc)
{
    /* Du dernier reflecteur au premier : H_k n'agit que sur les lignes k..m-1. */
    for (int k = n - 1; k >= 0; --k)
        appliquerGauche(m - k, nc, w1G[k], W + (size_t)k * m + k, betaG[k],
                        X + k, ldx);
}

void appliquerPB(int m, int n, const double complex *W,
                 const double complex *w1D, const double *betaD,
                 double complex *X, int ldx, int nc, double complex *tampon)
{
    /* G_k n'agit que sur les lignes k+1..n-1 ; G_k est hermitienne. La queue
     * de v est rangee dans la ligne k de W : on la recopie dans tampon pour
     * travailler sur un vecteur contigu. */
    for (int k = n - 3; k >= 0; --k) {
        if (betaD[k] == 0.0) continue;
        int l = n - k - 1;
        for (int j = 1; j < l; ++j) tampon[j] = W[k + (size_t)(k + 1 + j) * m];
        appliquerGauche(l, nc, w1D[k], tampon, betaD[k], X + k + 1, ldx);
    }
}

void factoriserQR(int m, int n, double complex *W,
                  double complex *w1Q, double *betaQ)
{
    for (int k = 0; k < n; ++k) {
        double complex *col = W + (size_t)k * m + k;
        double complex alpha = reflecteur(m - k, col, 1, &w1Q[k], &betaQ[k]);
        appliquerGauche(m - k, n - k - 1, w1Q[k], col, betaQ[k], col + m, m);
        col[0] = alpha;
    }
}
