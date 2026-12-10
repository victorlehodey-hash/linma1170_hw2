#ifndef HOUSEHOLDER_REEL_H
#define HOUSEHOLDER_REEL_H

/*
 * Etape 1 pour une matrice REELLE (parties imaginaires toutes nulles).
 *
 * Memes fonctions et meme rangement que 1householder.h, en arithmetique
 * reelle : un produit complexe coute 4 multiplications et 4 additions
 * reelles (contre 1 et 1), et un complexe occupe deux fois plus de memoire.
 * Les etapes 1 et 4 (O(m n^2)) sont donc environ 3 a 4 fois plus rapides.
 * Les etapes 2 et 3 sont deja reelles.
 *
 * Pour une matrice reelle, le reflecteur complexe de l'enonce est reel :
 * e^{i arg x_1} = signe(x_1) = +-1, et H = I - beta w w^T.
 */

/* Bidiagonalisation de W (m x n reelle, m >= n, ldw = m). Memes sorties que
 * bidiagonaliser() : d_k = W[k,k], e_k = W[k,k+1], queues des reflecteurs
 * sous la diagonale (gauche) et au-dela de la surdiagonale (droite),
 * w1 = 1 (ou 0 si beta = 0). tampon : m reels. */
void bidiagonaliserReel(int m, int n, double *W,
                        double *w1G, double *betaG,
                        double *w1D, double *betaD,
                        double *tampon);

/* X <- H_0 H_1 ... H_{n-1} X, X reelle m x nc (ldx). */
void appliquerQBReel(int m, int n, const double *W,
                     const double *w1G, const double *betaG,
                     double *X, int ldx, int nc);

/* X <- G_0 G_1 ... G_{n-3} X, X reelle n x nc (ldx).
 * tampon : TAILLE_BLOC * n reels. */
void appliquerPBReel(int m, int n, const double *W,
                     const double *w1D, const double *betaD,
                     double *X, int ldx, int nc, double *tampon);

/* Factorisation QR de Householder de W (m x n reelle, m >= n, ldw = m). */
void factoriserQRReel(int m, int n, double *W, double *w1, double *beta);

#endif
