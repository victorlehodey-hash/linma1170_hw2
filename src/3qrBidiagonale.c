#include <float.h>
#include <math.h>
#include <stddef.h>
#include "3qrBidiagonale.h"

/*
 * Etape 3 de l'enonce : iteration QR implicite de Golub-Kahan.
 *
 * Idee (CM "Eigenvalues", slides 56-57 ; APE-7) : appliquer a T = B^T B
 * l'algorithme QR symetrique avec decalage et deflation, sans jamais former
 * T. Chaque pas chasse un coefficient parasite le long de la bidiagonale par
 * des rotations de Givens (APE QR, section 2), qui ne modifient que deux
 * lignes ou deux colonnes.
 *
 * Notations : d[k] = b_kk, e[k] = b_{k,k+1} (k = 0..n-2). Convention de
 * l'enonce : J = [c -s; s c] avec (y z) J = (r 0) et J^T (y z)^T = (r 0)^T.
 */

double givens(double y, double z, double *c, double *s)
{
    double r = hypot(y, z);              /* hypot evite les debordements (APE QR) */
    if (r == 0.0) {
        *c = 1.0;
        *s = 0.0;
    } else {
        *c = y / r;
        *s = z / r;
    }
    return r;
}

/* X <- X J sur les colonnes i et j de X (n x n, par colonnes) :
 * col_i <- c col_i + s col_j, col_j <- -s col_i + c col_j.
 * Sert a accumuler U_B <- U_B J et V_B <- V_B J. Deux colonnes contigues. */
static void tournerColonnes(int n, double *X, int i, int j, double c, double s)
{
    if (X == NULL) return;
    double *restrict xi = X + (size_t)i * n, *restrict xj = X + (size_t)j * n;
    for (int k = 0; k < n; ++k) {
        double a = xi[k], b = xj[k];
        xi[k] = c * a + s * b;
        xj[k] = -s * a + c * b;
    }
}

/*
 * Valeur propre de [a b; b c] la plus proche de c. Les valeurs propres sont
 * c + delta -+ sqrt(delta^2 + b^2), delta = (a - c)/2 ; la plus proche de c
 * s'ecrit, en multipliant par la quantite conjuguee,
 *     mu = c - b^2 / (delta + sign(delta) sqrt(delta^2 + b^2)),
 * sans soustraction de nombres voisins (meme argument que le choix du signe
 * du reflecteur de Householder, CM slide 53).
 */
double decalageWilkinson(double a, double b, double c)
{
    double delta = 0.5 * (a - c);
    double r = hypot(delta, b);
    double den = delta + (delta >= 0.0 ? r : -r);
    if (den == 0.0) return c;                   /* b = 0 et a = c */
    return c - b * (b / den);
}

/*
 * Diagonale nulle, d_k = 0 avec k < q (enonce, point 2) : pour j = k+1..q,
 * rotation a gauche sur les lignes j et k qui annule b_kj dans (d_j b_kj) ;
 * elle cree b_{k,j+1} si j < q. Au final e_k = 0 : le bloc est scinde.
 */
static void annulerLigne(int n, double *d, double *e, int k, int q, double *UB)
{
    double z = e[k];                        /* b_{k,k+1} */
    e[k] = 0.0;
    for (int j = k + 1; j <= q; ++j) {
        double c, s;
        d[j] = givens(d[j], z, &c, &s);
        /* ligne j <- c ligne_j + s ligne_k, ligne k <- -s ligne_j + c ligne_k */
        if (j < q) {
            z = -s * e[j];                  /* b_{k,j+1} */
            e[j] = c * e[j];
        }
        tournerColonnes(n, UB, j, k, c, s);
    }
}

/*
 * Diagonale nulle, d_q = 0 : pour j = q-1..p, rotation a droite sur les
 * colonnes j et q qui annule b_jq dans (d_j b_jq) ; elle cree b_{j-1,q}
 * si j > p. Au final e_{q-1} = 0.
 */
static void annulerColonne(int n, double *d, double *e, int p, int q, double *VB)
{
    double z = e[q - 1];                    /* b_{q-1,q} */
    e[q - 1] = 0.0;
    for (int j = q - 1; j >= p; --j) {
        double c, s;
        d[j] = givens(d[j], z, &c, &s);
        /* col_j <- c col_j + s col_q, col_q <- -s col_j + c col_q */
        if (j > p) {
            z = -s * e[j - 1];              /* b_{j-1,q} */
            e[j - 1] = c * e[j - 1];
        }
        tournerColonnes(n, VB, j, q, c, s);
    }
}

/*
 * Un pas de Golub-Kahan sur le bloc p..q avec le decalage mu (enonce, point 4).
 * La premiere rotation est celle d'un pas QR sur T - mu I ; les suivantes
 * chassent le coefficient parasite vers le bas.
 */
static void pasGolubKahan(int n, double *d, double *e, int p, int q, double mu,
                          double *UB, double *VB)
{
    double y = d[p] * d[p] - mu, z = d[p] * e[p];
    for (int k = p; k < q; ++k) {
        double c, s;

        /* Rotation a droite sur les colonnes k et k+1 : annule z dans (y z). */
        double r = givens(y, z, &c, &s);
        if (k > p) e[k - 1] = r;            /* ligne k-1 : (e_{k-1}, parasite) -> (r, 0) */
        double dk = d[k], ek = e[k], dk1 = d[k + 1];
        d[k] = c * dk + s * ek;
        e[k] = -s * dk + c * ek;
        double parasite = s * dk1;          /* b_{k+1,k} */
        d[k + 1] = c * dk1;
        tournerColonnes(n, VB, k, k + 1, c, s);

        /* Rotation a gauche sur les lignes k et k+1 : annule b_{k+1,k}. */
        d[k] = givens(d[k], parasite, &c, &s);
        ek = e[k];
        dk1 = d[k + 1];
        e[k] = c * ek + s * dk1;
        d[k + 1] = -s * ek + c * dk1;
        if (k + 1 < q) {                    /* cree b_{k,k+2} */
            y = e[k];
            z = s * e[k + 1];
            e[k + 1] = c * e[k + 1];
        }
        tournerColonnes(n, UB, k, k + 1, c, s);
    }
}

/* Boucle principale (points 1 a 4 de l'enonce) sur B deja mise a l'echelle. */
static int iterer(int n, double *d, double *e, double *UB, double *VB,
                  double seuil, int maxPas, int *nbPas, int *nbDiagNulle)
{
    int q = n - 1;
    for (;;) {
        /* 1. Deflation : test absolu (Weyl : sigma deplacees d'au plus tau ||B||). */
        for (int k = 0; k <= q; ++k) {
            if (fabs(d[k]) <= seuil) d[k] = 0.0;
            if (k < q && fabs(e[k]) <= seuil) e[k] = 0.0;
        }
        while (q > 0 && e[q - 1] == 0.0) --q;     /* partie deja diagonale */
        if (q == 0) return 0;
        int p = q - 1;                             /* plus grand bloc p..q */
        while (p > 0 && e[p - 1] != 0.0) --p;

        /* 2. Diagonale nulle : on scinde le bloc. */
        int kNul = -1;
        for (int k = p; k <= q && kNul < 0; ++k)
            if (d[k] == 0.0) kNul = k;
        if (kNul >= 0) {
            ++*nbDiagNulle;
            if (kNul < q) annulerLigne(n, d, e, kNul, q, UB);
            else annulerColonne(n, d, e, p, q, VB);
            continue;
        }

        if (*nbPas >= maxPas) return 1;            /* pas de convergence */

        /* 3. Decalage de Wilkinson : bloc 2x2 final de T restreinte au bloc. */
        double a = d[q - 1] * d[q - 1] + (q - 1 > p ? e[q - 2] * e[q - 2] : 0.0);
        double b = d[q - 1] * e[q - 1];
        double c = d[q] * d[q] + e[q - 1] * e[q - 1];
        double mu = decalageWilkinson(a, b, c);

        /* 4. Pas de Golub-Kahan. */
        pasGolubKahan(n, d, e, p, q, mu, UB, VB);
        ++*nbPas;
    }
}

int qrBidiagonale(int n, double *d, double *e, double *UB, double *VB,
                  int maxPas, int *nbPas, int *nbDiagNulle)
{
    *nbPas = 0;
    *nbDiagNulle = 0;
    if (n <= 1) return 0;

    /* ||B|| = max_k (|d_k| + |e_k|), calcule une fois (comme eta en APE-7). */
    double normeB = 0.0;
    for (int k = 0; k < n; ++k) {
        double v = fabs(d[k]) + (k + 1 < n ? fabs(e[k]) : 0.0);
        if (v > normeB) normeB = v;
    }
    if (normeB == 0.0) return 0;                  /* B = 0 : deja diagonale */

    /* Mise a l'echelle B <- B / ||B|| : les carres d_k^2, e_k^2 du decalage
     * et du premier pas ne debordent plus, meme pour ||B|| ~ 1e200. Les
     * rotations ne dependent pas de l'echelle ; on remultiplie a la fin. */
    for (int k = 0; k < n; ++k) {
        d[k] /= normeB;
        if (k + 1 < n) e[k] /= normeB;
    }
    double seuil = 10.0 * DBL_EPSILON;            /* tau ||B||, tau = 10 eps, ||B|| = 1 */

    int statut = iterer(n, d, e, UB, VB, seuil, maxPas, nbPas, nbDiagNulle);

    for (int k = 0; k < n; ++k) {
        d[k] *= normeB;
        if (k + 1 < n) e[k] *= normeB;
    }
    return statut;
}
