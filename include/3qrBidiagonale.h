#ifndef QR_BIDIAGONALE_H
#define QR_BIDIAGONALE_H

/*
 * Etape 3 : iteration QR implicite de Golub-Kahan sur la bidiagonale reelle
 * B (diagonale d[0..n-1], surdiagonale e[0..n-2]), enonce section 3.2.
 *
 * En sortie, d contient les valeurs singulieres (signes quelconques, non
 * triees) et e est nul. Les rotations de gauche sont accumulees dans
 * UB (n x n, par colonnes) et celles de droite dans VB, si ces pointeurs
 * ne sont pas NULL ; UB et VB doivent valoir I en entree.
 *
 * nbPas : nombre de pas de Golub-Kahan effectues.
 * nbDiagNulle : nombre de passages par le cas d_k = 0.
 * Renvoie 0 si la convergence est obtenue en au plus maxPas pas, 1 sinon.
 */
int qrBidiagonale(int n, double *d, double *e, double *UB, double *VB,
                  int maxPas, int *nbPas, int *nbDiagNulle);

/* Decalage de Wilkinson : valeur propre de [a b; b c] la plus proche de c. */
double decalageWilkinson(double a, double b, double c);

/* Rotation de Givens qui annule z dans (y z) : r = hypot(y, z), c = y/r,
 * s = z/r (c = 1, s = 0 si r = 0). Renvoie r. */
double givens(double y, double z, double *c, double *s);

#endif
