#include <math.h>
#include <stddef.h>
#include "2bidiagReelle.h"

/*
 * Etape 2 de l'enonce : D_L = diag(pi_k), D_R = diag(chi_k), |pi_k| = |chi_k| = 1,
 * telles que D_L^* B D_R soit reelle, a coefficients positifs ou nuls.
 *
 *   chi_0 = 1,  pi_k = d_k chi_k / |d_k|,  chi_{k+1} = pi_k conj(e_k) / |e_k|
 *   (pi_k = chi_k si d_k = 0, chi_{k+1} = 1 si e_k = 0).
 *
 * Verification : conj(pi_k) d_k chi_k = |d_k|^2 |chi_k|^2 / |d_k| = |d_k| et
 * conj(pi_k) e_k chi_{k+1} = |pi_k|^2 |e_k|^2 / |e_k| = |e_k|.
 * Comme B = D_L Btilde D_R^*, on a A = (Q_B D_L) Btilde (P_B D_R)^*.
 */
void rendreReelle(int m, int n, const double complex *W,
                  double *d, double *e,
                  double complex *pi, double complex *chi)
{
    double complex chik = 1.0;
    for (int k = 0; k < n; ++k) {
        double complex dk = W[k + (size_t)k * m];
        double ad = cabs(dk);
        double complex pik = (ad == 0.0) ? chik : (dk / ad) * chik;
        chi[k] = chik;
        pi[k] = pik;
        d[k] = ad;
        if (k + 1 < n) {
            double complex ek = W[k + (size_t)(k + 1) * m];
            double ae = cabs(ek);
            e[k] = ae;
            chik = (ae == 0.0) ? 1.0 : pik * (conj(ek) / ae);
        } else {
            e[k] = 0.0;
        }
    }
}
