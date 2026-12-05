#include <math.h>
#include <stddef.h>
#include "2bidiagReelle.h"

void rendreReelle(int m, int n, const double complex *W,
                  double *d, double *e,
                  double complex *pi, double complex *chi)
{
    double complex chik = 1.0;
    for (int k = 0; k < n; ++k) {
        double complex dk = W[k + (size_t)k * m];
        double ad = cabs(dk);
        double complex pik = (ad == 0.0) ? chik : (dk / ad) * chik;
        if (ad != 0.0) pik /= cabs(pik);   /* reprojette sur le cercle unite */
        chi[k] = chik;
        pi[k] = pik;
        d[k] = ad;
        if (k + 1 < n) {
            double complex ek = W[k + (size_t)(k + 1) * m];
            double ae = cabs(ek);
            e[k] = ae;
            chik = (ae == 0.0) ? 1.0 : pik * (conj(ek) / ae);
            if (ae != 0.0) chik /= cabs(chik);
        } else {
            e[k] = 0.0;
        }
    }
}
