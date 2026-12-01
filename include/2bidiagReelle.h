#ifndef BIDIAG_REELLE_H
#define BIDIAG_REELLE_H

#include <complex.h>

/*
 * Etape 2 : rendre la bidiagonale reelle (enonce, section 3.2).
 * Lit d_k = W[k,k] et e_k = W[k,k+1] (complexes, ldw = m) et calcule
 * D_L = diag(pi), D_R = diag(chi) tels que D_L^* B D_R soit reelle et
 * positive : d[k] = |d_k|, e[k] = |e_k| (e[n-1] = 0).
 */
void rendreReelle(int m, int n, const double complex *W,
                  double *d, double *e,
                  double complex *pi, double complex *chi);

#endif
