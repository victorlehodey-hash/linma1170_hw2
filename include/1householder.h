#ifndef HOUSEHOLDER_H
#define HOUSEHOLDER_H

#include <complex.h>

/*
 * Etape 1 : bidiagonalisation de Householder (enonce, section 3.2), m >= n.
 *
 * En entree, W (m x n, par colonnes, ldw = m) contient une copie de A.
 * En sortie :
 *   - diagonale W[k,k] = d_k et surdiagonale W[k,k+1] = e_k de B (complexes) ;
 *   - sous la diagonale de la colonne k : la queue du vecteur w du reflecteur
 *     a gauche H_k (sa premiere composante est w1G[k]) ;
 *   - au-dela de la surdiagonale de la ligne k : la queue du vecteur v du
 *     reflecteur a droite G_k (premiere composante w1D[k]).
 * H_k = I - betaG[k] w w^*, G_k = I - betaD[k] v v^*, beta = 0 <=> identite.
 * tampon : espace de travail de m complexes.
 */
void bidiagonaliser(int m, int n, double complex *W,
                    double complex *w1G, double *betaG,
                    double complex *w1D, double *betaD,
                    double complex *tampon);

/* X <- H_0 H_1 ... H_{n-1} X, X de taille m x nc (assemblage de U). */
void appliquerQB(int m, int n, const double complex *W,
                 const double complex *w1G, const double *betaG,
                 double complex *X, int ldx, int nc);

/* X <- G_0 G_1 ... G_{n-3} X, X de taille n x nc (assemblage de V).
 * tampon : espace de travail de n complexes. */
void appliquerPB(int m, int n, const double complex *W,
                 const double complex *w1D, const double *betaD,
                 double complex *X, int ldx, int nc, double complex *tampon);

void factoriserQR(int m, int n, double complex *W,
                  double complex *w1Q, double *betaQ);

#endif
