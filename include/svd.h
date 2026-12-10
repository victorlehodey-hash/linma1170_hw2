#ifndef SVD_H
#define SVD_H

#include <complex.h>

/*
 * SVD reduite A = U diag(s) V^* d'une matrice pleine complexe m x n
 * (signature imposee par l'enonce, section 1).
 *
 * Stockage par colonnes : a_ij = A[i + j*lda], lda >= m. A n'est pas modifiee.
 * s : p = min(m, n) valeurs singulieres, ordre decroissant.
 * U : m x p (ldu >= m), V : n x p (ldv >= n), V et non V^*.
 * U == NULL ou V == NULL : vecteurs correspondants non calcules.
 *
 * Renvoie 0 si succes, -1 si les arguments sont invalides,
 * 1 si l'iteration QR ne converge pas, 2 si l'allocation echoue.
 */
int svd(int m, int n, const double complex *A, int lda,
        double *s,
        double complex *U, int ldu,
        double complex *V, int ldv);

/* Statistiques du dernier appel a svd() (section 4, performances). */
typedef struct {
    double tempsBidiag;      /* etape 1 : bidiagonalisation de Householder */
    double tempsReelle;      /* etape 2 : bidiagonale rendue reelle */
    double tempsQR;          /* etape 3 : iteration QR implicite */
    double tempsAssemblage;  /* etape 4 : signes, tri, U = Q_B D_L U_B, V = P_B D_R V_B */
    int nbPas;               /* nombre de pas de Golub-Kahan */
    int nbDiagNulle;         /* nombre de passages par le cas d_k = 0 */
} StatsSVD;

extern StatsSVD statsSVD;

/* 1 (defaut) : une matrice dont toutes les parties imaginaires sont nulles est
 * traitee en arithmetique reelle (environ 3 fois plus rapide). 0 : toujours en
 * complexe (utile pour comparer les deux chemins, section 4). */
extern int svdCheminReel;
/* 1 si le dernier appel a svd() a pris le chemin reel. */
extern int svdDernierReel;

/* Acces aux statistiques depuis Python (ctypes). */
void lireStatsSVD(double temps[4], int compteurs[2]);

#endif
