/* Un test par etape de l'algorithme (enonce, section 3.2), puis tests de la
 * fonction svd() sur les cas particuliers. Usage : ./bin/test_etapes */
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "svd.h"
#include "1householder.h"
#include "2bidiagReelle.h"
#include "3qrBidiagonale.h"

#define EPS DBL_EPSILON

static int echec = 0;
static void verifier(int ok, const char *nom, double valeur)
{
    printf("[%s] %-62s %.2e\n", ok ? " OK  " : "ECHEC", nom, valeur);
    if (!ok) echec = 1;
}

static double aleatoire(void) { return 2.0 * rand() / RAND_MAX - 1.0; }

static double complex *matriceAleatoire(int m, int n, int complexe)
{
    double complex *A = malloc((size_t)m * n * sizeof *A);
    for (size_t k = 0; k < (size_t)m * n; ++k)
        A[k] = aleatoire() + (complexe ? I * aleatoire() : 0.0);
    return A;
}

static double normeF(int m, int n, const double complex *A, int lda)
{
    double s = 0.0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) {
            double complex a = A[i + (size_t)j * lda];
            s += creal(a * conj(a));
        }
    return sqrt(s);
}

/* ||Q^* Q - I||_F, Q de taille l x p. */
static double ecartOrthonormal(int l, int p, const double complex *Q, int ldq)
{
    double e2 = 0.0;
    for (int j = 0; j < p; ++j)
        for (int k = 0; k < p; ++k) {
            double complex g = (j == k) ? -1.0 : 0.0;
            for (int i = 0; i < l; ++i)
                g += conj(Q[i + (size_t)j * ldq]) * Q[i + (size_t)k * ldq];
            e2 += creal(g * conj(g));
        }
    return sqrt(e2);
}

/* ||A - U diag(s) V^*||_F (absolu). */
static double residu(int m, int n, const double complex *A, int lda, const double *s,
                     const double complex *U, int ldu, const double complex *V, int ldv)
{
    int p = m < n ? m : n;
    double r2 = 0.0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) {
            double complex x = A[i + (size_t)j * lda];
            for (int k = 0; k < p; ++k)
                x -= U[i + (size_t)k * ldu] * s[k] * conj(V[j + (size_t)k * ldv]);
            r2 += creal(x * conj(x));
        }
    return sqrt(r2);
}

/* ---------------------------------------------------------------------- */
/* Etape 1 : A = Q_B B P_B^*, Q_B et P_B unitaires.                        */
/* ---------------------------------------------------------------------- */
static void testBidiagonalisation(int m, int n, int complexe)
{
    double complex *A = matriceAleatoire(m, n, complexe);
    double complex *W = malloc((size_t)m * n * sizeof *W);
    memcpy(W, A, (size_t)m * n * sizeof *W);
    double complex *w1G = malloc(n * sizeof *w1G), *w1D = malloc(n * sizeof *w1D);
    double *bG = malloc(n * sizeof *bG), *bD = malloc(n * sizeof *bD);
    double complex *t = malloc((size_t)TAILLE_BLOC * m * sizeof *t);   /* m >= n */
    bidiagonaliser(m, n, W, w1G, bG, w1D, bD, t);

    /* X = B (m x n), puis X <- Q_B X, puis X <- X P_B^* = (P_B X^*)^*. */
    double complex *X = calloc((size_t)m * n, sizeof *X);
    for (int k = 0; k < n; ++k) {
        X[k + (size_t)k * m] = W[k + (size_t)k * m];
        if (k + 1 < n) X[k + (size_t)(k + 1) * m] = W[k + (size_t)(k + 1) * m];
    }
    appliquerQB(m, n, W, w1G, bG, X, m, n);
    double complex *Y = malloc((size_t)n * m * sizeof *Y);   /* Y = X^* */
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) Y[j + (size_t)i * n] = conj(X[i + (size_t)j * m]);
    appliquerPB(m, n, W, w1D, bD, Y, n, m, t);
    double r2 = 0.0;
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) {
            double complex x = A[i + (size_t)j * m] - conj(Y[j + (size_t)i * n]);
            r2 += creal(x * conj(x));
        }
    double rel = sqrt(r2) / normeF(m, n, A, m);

    /* Q_B unitaire : Q_B I (m x m). P_B unitaire : P_B I (n x n). */
    double complex *Q = calloc((size_t)m * m, sizeof *Q);
    for (int k = 0; k < m; ++k) Q[k + (size_t)k * m] = 1.0;
    appliquerQB(m, n, W, w1G, bG, Q, m, m);
    double complex *P = calloc((size_t)n * n, sizeof *P);
    for (int k = 0; k < n; ++k) P[k + (size_t)k * n] = 1.0;
    appliquerPB(m, n, W, w1D, bD, P, n, n, t);

    char nom[100];
    snprintf(nom, sizeof nom, "etape 1 : ||A - Q_B B P_B^*||/||A||, %s %dx%d",
             complexe ? "complexe" : "reelle", m, n);
    verifier(rel < 100 * EPS, nom, rel);
    double eq = ecartOrthonormal(m, m, Q, m), ep = ecartOrthonormal(n, n, P, n);
    snprintf(nom, sizeof nom, "etape 1 : Q_B et P_B unitaires, %dx%d", m, n);
    verifier(eq < 100 * EPS && ep < 100 * EPS, nom, fmax(eq, ep));

    free(A); free(W); free(w1G); free(w1D); free(bG); free(bD); free(t);
    free(X); free(Y); free(Q); free(P);
}

/* ---------------------------------------------------------------------- */
/* Etape 2 : conj(pi_k) d_k chi_k = |d_k|, conj(pi_k) e_k chi_{k+1} = |e_k|  */
/* ---------------------------------------------------------------------- */
static void testReelle(void)
{
    int m = 6, n = 5;
    double complex *W = matriceAleatoire(m, n, 1);
    W[2 + 2 * m] = 0.0;          /* d_2 = 0 */
    W[3 + 4 * m] = 0.0;          /* e_3 = 0 */
    double d[5], e[5];
    double complex pi[5], chi[5];
    rendreReelle(m, n, W, d, e, pi, chi);
    double err = 0.0;
    for (int k = 0; k < n; ++k) {
        err = fmax(err, fabs(cabs(pi[k]) - 1.0) + fabs(cabs(chi[k]) - 1.0));
        err = fmax(err, cabs(conj(pi[k]) * W[k + k * m] * chi[k] - d[k]));
        if (k + 1 < n)
            err = fmax(err, cabs(conj(pi[k]) * W[k + (k + 1) * m] * chi[k + 1] - e[k]));
    }
    verifier(err < 10 * EPS, "etape 2 : D_L^* B D_R reelle positive (d_2 = 0, e_3 = 0)", err);
    free(W);
}

/* ---------------------------------------------------------------------- */
/* Etape 3 : Givens, Wilkinson, QR sur des bidiagonales reelles.           */
/* ---------------------------------------------------------------------- */
static void testGivensWilkinson(void)
{
    double c, s, r = givens(3.0, 4.0, &c, &s);
    double err = fabs(r - 5.0) + fabs(3.0 * c + 4.0 * s - 5.0) + fabs(-3.0 * s + 4.0 * c);
    givens(0.0, 0.0, &c, &s);
    err += fabs(c - 1.0) + fabs(s);
    verifier(err < 10 * EPS, "givens : (3 4) J = (5 0), J = I si r = 0", err);

    /* [a b; b c] : valeurs propres (a+c)/2 +- sqrt(((a-c)/2)^2 + b^2). */
    double a = 2.0, b = 1e-3, cc = 1.0;
    double mu = decalageWilkinson(a, b, cc);
    double exact = 0.5 * (a + cc) - sqrt(0.25 * (a - cc) * (a - cc) + b * b);
    double e1 = fabs(mu - exact);
    e1 += fabs(decalageWilkinson(1.0, 0.0, 1.0) - 1.0);    /* delta = b = 0 */
    /* delta = 0 : 0 et 2 sont a egale distance de c = 1 ; avec sign(0) = +1,
     * la formule renvoie c + delta - sqrt(delta^2 + b^2) = 0. */
    e1 += fabs(decalageWilkinson(1.0, 1.0, 1.0) - 0.0);
    verifier(e1 < 10 * EPS, "wilkinson : valeur propre la plus proche de c", e1);
}

/* B = U_B diag(d) V_B^T avec d, e quelconques ; invariants exacts :
 * sum sigma^2 = ||B||_F^2 et prod sigma = prod |d_k|. */
static void testQR(int n, const double *d0, const double *e0, const char *nom)
{
    double *d = malloc(n * sizeof *d), *e = malloc(n * sizeof *e);
    double *UB = calloc((size_t)n * n, sizeof *UB), *VB = calloc((size_t)n * n, sizeof *VB);
    memcpy(d, d0, n * sizeof *d);
    memcpy(e, e0, n * sizeof *e);
    for (int k = 0; k < n; ++k) UB[k + k * n] = VB[k + k * n] = 1.0;
    int nbPas, nbNul;
    int st = qrBidiagonale(n, d, e, UB, VB, 30 * n, &nbPas, &nbNul);

    double normeB = 0.0, err = 0.0, ortho = 0.0;
    for (int k = 0; k < n; ++k)
        normeB = fmax(normeB, fabs(d0[k]) + (k + 1 < n ? fabs(e0[k]) : 0.0));
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            double bij = (i == j) ? d0[i] : (j == i + 1 ? e0[i] : 0.0), x = bij;
            for (int k = 0; k < n; ++k) x -= UB[i + k * n] * d[k] * VB[j + k * n];
            err = fmax(err, fabs(x));
            double gu = (i == j) ? -1.0 : 0.0, gv = gu;
            for (int k = 0; k < n; ++k) {
                gu += UB[k + i * n] * UB[k + j * n];
                gv += VB[k + i * n] * VB[k + j * n];
            }
            ortho = fmax(ortho, fmax(fabs(gu), fabs(gv)));
        }
    double eNul = 0.0;
    for (int k = 0; k + 1 < n; ++k) eNul = fmax(eNul, fabs(e[k]));
    char lib[120];
    snprintf(lib, sizeof lib, "etape 3 : %s (%d pas, %d d_k nuls)", nom, nbPas, nbNul);
    verifier(st == 0 && eNul == 0.0 && err <= 100 * n * EPS * normeB
             && ortho < 100 * n * EPS, lib, err / fmax(normeB, 1e-300) + ortho);
    free(d); free(e); free(UB); free(VB);
}

static void testsQR(void)
{
    enum { N = 40 };
    double d[N], e[N];
    for (int k = 0; k < N; ++k) { d[k] = aleatoire(); e[k] = aleatoire(); }
    e[N - 1] = 0.0;
    testQR(N, d, e, "bidiagonale aleatoire 40x40");

    for (int k = 0; k < N; ++k) { d[k] = 1.0 + aleatoire(); e[k] = 1.0 + aleatoire(); }
    d[17] = 0.0;                                  /* d_k nul au milieu */
    testQR(N, d, e, "d_17 = 0 (rotations a gauche)");
    d[17] = 1.0;
    d[N - 1] = 0.0;                               /* d_q nul */
    testQR(N, d, e, "d_q = 0 (rotations a droite)");
    d[0] = 0.0; d[5] = 0.0; d[6] = 0.0;           /* plusieurs zeros */
    testQR(N, d, e, "d_0 = d_5 = d_6 = d_q = 0");

    for (int k = 0; k < N; ++k) { d[k] = pow(10.0, -k / 3.0); e[k] = 0.5 * d[k]; }
    testQR(N, d, e, "bidiagonale graduee (d_k = 10^(-k/3))");

    /* Non-convergence : maxPas = 0 doit renvoyer 1. */
    for (int k = 0; k < N; ++k) { d[k] = 1.0; e[k] = 1.0; }
    int nbPas, nbNul;
    int st = qrBidiagonale(N, d, e, NULL, NULL, 0, &nbPas, &nbNul);
    verifier(st == 1, "etape 3 : nombre maximal de pas atteint -> code 1", (double)st);
}

/* ---------------------------------------------------------------------- */
/* svd() complete : cas particuliers de l'enonce.                         */
/* ---------------------------------------------------------------------- */
static void testCas(int m, int n, double complex *A, int lda, const char *nom, double tolAbs)
{
    int p = m < n ? m : n;
    double *s = malloc(p * sizeof *s), *s2 = malloc(p * sizeof *s2);
    double complex *U = malloc((size_t)m * p * sizeof *U), *V = malloc((size_t)n * p * sizeof *V);
    double complex *copie = malloc((size_t)lda * n * sizeof *copie);
    memcpy(copie, A, (size_t)lda * n * sizeof *copie);
    int st = svd(m, n, A, lda, s, U, m, V, n);
    double nA = normeF(m, n, A, lda);
    double r = residu(m, n, A, lda, s, U, m, V, n);
    double rel = (nA > 0) ? r / nA : r;                      /* absolu si A = 0 */
    double eu = ecartOrthonormal(m, p, U, m), ev = ecartOrthonormal(n, p, V, n);
    int ordre = 1;
    for (int k = 0; k < p; ++k)
        if (s[k] < 0 || (k > 0 && s[k] > s[k - 1])) ordre = 0;
    /* Valeurs seules (U = V = NULL) : memes sigma, A inchangee. */
    int st2 = svd(m, n, A, lda, s2, NULL, 0, NULL, 0);
    double ds = 0.0;
    for (int k = 0; k < p; ++k) ds = fmax(ds, fabs(s[k] - s2[k]));
    int intacte = memcmp(copie, A, (size_t)lda * n * sizeof *copie) == 0;
    double val = fmax(fmax(rel, eu), ev);
    verifier(st == 0 && st2 == 0 && ordre && intacte && val < tolAbs
             && ds <= 10 * EPS * fmax(s[0], 1.0), nom, val);
    free(s); free(s2); free(U); free(V); free(copie);
}

static void testsSVD(void)
{
    double complex *A;
    A = matriceAleatoire(7, 4, 1); testCas(7, 4, A, 7, "svd : complexe 7x4", 1e-13); free(A);
    A = matriceAleatoire(4, 7, 1); testCas(4, 7, A, 4, "svd : complexe 4x7 (m < n, via A^*)", 1e-13); free(A);
    A = matriceAleatoire(30, 30, 0); testCas(30, 30, A, 30, "svd : reelle 30x30", 1e-13); free(A);
    A = matriceAleatoire(1, 9, 1); testCas(1, 9, A, 1, "svd : une seule ligne 1x9", 1e-13); free(A);
    A = matriceAleatoire(9, 1, 1); testCas(9, 1, A, 9, "svd : une seule colonne 9x1", 1e-13); free(A);
    A = matriceAleatoire(1, 1, 1); testCas(1, 1, A, 1, "svd : 1x1", 1e-13); free(A);

    A = matriceAleatoire(12, 5, 1);               /* lda = 12 > m = 8 */
    testCas(8, 5, A, 12, "svd : lda > m (8x5 dans un tableau 12x5)", 1e-13); free(A);

    A = calloc(6 * 4, sizeof *A);
    testCas(6, 4, A, 6, "svd : matrice nulle (residu absolu)", 1e-13);
    free(A);

    /* Rang deficient : A = x y^* + z w^* (rang 2), 8x6. */
    A = calloc(8 * 6, sizeof *A);
    double complex x[8], z[8], y[6], w[6];
    for (int i = 0; i < 8; ++i) { x[i] = aleatoire() + I * aleatoire(); z[i] = aleatoire(); }
    for (int j = 0; j < 6; ++j) { y[j] = aleatoire() + I * aleatoire(); w[j] = aleatoire() * I; }
    for (int j = 0; j < 6; ++j)
        for (int i = 0; i < 8; ++i) A[i + j * 8] = x[i] * conj(y[j]) + z[i] * conj(w[j]);
    testCas(8, 6, A, 8, "svd : rang 2 (8x6)", 1e-13);
    double s[6];
    svd(8, 6, A, 8, s, NULL, 0, NULL, 0);
    verifier(s[2] < 10 * EPS * s[0], "svd : rang 2 -> sigma_3..6 de l'ordre de eps sigma_1", s[2] / s[0]);
    free(A);

    /* Exemple de la section 3.1 : sigma_2 = delta = 1e-9. */
    double delta = 1e-9;
    double complex B[6] = {1, delta, 0, 1, 0, delta};
    testCas(3, 2, B, 3, "svd : exemple 3x2 de la section 3.1", 1e-13);
    double sB[2];
    svd(3, 2, B, 3, sB, NULL, 0, NULL, 0);
    double errS = fmax(fabs(sB[0] - sqrt(2 + delta * delta)), fabs(sB[1] - delta));
    verifier(errS < 10 * EPS * sB[0], "svd : section 3.1, sigma_2 = 1e-9 retrouvee", errS);

    /* m >> n : QR prealable (U demande si m >= 3 n, valeurs seules si m >= 2 n). */
    A = matriceAleatoire(400, 20, 1); testCas(400, 20, A, 400, "svd : m >> n, QR prealable (400x20)", 1e-13); free(A);
    A = matriceAleatoire(20, 400, 1); testCas(20, 400, A, 20, "svd : m << n, QR prealable sur A^* (20x400)", 1e-13); free(A);
    A = matriceAleatoire(50, 20, 0);  /* 2,5 n : QR pour les valeurs seules, pas pour la SVD complete */
    testCas(50, 20, A, 50, "svd : 50x20, valeurs seules (QR) = SVD complete (sans QR)", 1e-13); free(A);
    A = matriceAleatoire(60, 20, 1);  /* lda > m avec QR prealable */
    testCas(50, 20, A, 60, "svd : QR prealable avec lda > m (50x20 dans 60x20)", 1e-13); free(A);

    /* Mise a l'echelle : sigma(c A) = c sigma(A), meme pour c = 1e200 ou 1e-200
     * (sans mise a l'echelle, les carres debordent ou deviennent nuls). */
    {
        double complex *A0 = matriceAleatoire(12, 7, 1), *Ac = malloc(12 * 7 * sizeof *Ac);
        double s0[7], sc[7], echelles[2] = {1e200, 1e-200};
        svd(12, 7, A0, 12, s0, NULL, 0, NULL, 0);
        for (int t = 0; t < 2; ++t) {
            double c = echelles[t], err = 0.0;
            for (int k = 0; k < 12 * 7; ++k) Ac[k] = c * A0[k];
            int st = svd(12, 7, Ac, 12, sc, NULL, 0, NULL, 0);
            for (int k = 0; k < 7; ++k) err = fmax(err, fabs(sc[k] / c - s0[k]) / s0[0]);
            verifier(st == 0 && err < 100 * EPS,
                     t == 0 ? "svd : sigma(1e200 A) = 1e200 sigma(A) (pas de debordement)"
                            : "svd : sigma(1e-200 A) = 1e-200 sigma(A) (pas de sous-depassement)", err);
        }
        free(A0); free(Ac);
    }

    /* Arguments invalides. */
    double complex C[4] = {1, 2, 3, 4}, U4[4], V4[4];
    double s2[2];
    int ok = svd(0, 2, C, 1, s2, NULL, 0, NULL, 0) == -1
             && svd(2, 2, C, 1, s2, NULL, 0, NULL, 0) == -1       /* lda < m */
             && svd(2, 2, NULL, 2, s2, NULL, 0, NULL, 0) == -1
             && svd(2, 2, C, 2, NULL, NULL, 0, NULL, 0) == -1
             && svd(2, 2, C, 2, s2, U4, 1, V4, 2) == -1           /* ldu < m */
             && svd(2, 2, C, 2, s2, U4, 2, V4, 1) == -1;          /* ldv < n */
    verifier(ok, "svd : arguments invalides -> -1", 0.0);

    /* U seul ou V seul : memes vecteurs que la SVD complete. */
    A = matriceAleatoire(9, 6, 1);
    double sa[6], sb[6], sc[6];
    double complex Ua[54], Va[36], Ub[54], Vc[36];
    svd(9, 6, A, 9, sa, Ua, 9, Va, 6);
    svd(9, 6, A, 9, sb, Ub, 9, NULL, 0);
    svd(9, 6, A, 9, sc, NULL, 0, Vc, 6);
    double dif = 0.0;
    for (int k = 0; k < 54; ++k) dif = fmax(dif, cabs(Ua[k] - Ub[k]));
    for (int k = 0; k < 36; ++k) dif = fmax(dif, cabs(Va[k] - Vc[k]));
    verifier(dif == 0.0, "svd : U seul / V seul identiques a la SVD complete", dif);
    free(A);

    /* Arguments non finis : NaN ou inf -> -1. */
    {
        double complex N[4] = {1, 2, NAN, 4}, F[4] = {1, INFINITY * I, 3, 4};
        double sN[2];
        verifier(svd(2, 2, N, 2, sN, NULL, 0, NULL, 0) == -1
                 && svd(2, 2, F, 2, sN, NULL, 0, NULL, 0) == -1,
                 "svd : NaN ou inf en entree -> -1", 0.0);
    }
}

/* ---------------------------------------------------------------------- */
/* Chemin reel (A a parties imaginaires nulles) contre chemin complexe.    */
/* ---------------------------------------------------------------------- */
static void testCheminReel(int m, int n, const char *nom)
{
    int p = m < n ? m : n;
    double complex *A = matriceAleatoire(m, n, 0);
    double *sR = malloc(p * sizeof *sR), *sC = malloc(p * sizeof *sC);
    double complex *U = malloc((size_t)m * p * sizeof *U), *V = malloc((size_t)n * p * sizeof *V);
    double complex *UC = malloc((size_t)m * p * sizeof *UC), *VC = malloc((size_t)n * p * sizeof *VC);
    int st1 = svd(m, n, A, m, sR, U, m, V, n);
    int reel = svdDernierReel;
    svdCheminReel = 0;
    int st2 = svd(m, n, A, m, sC, UC, m, VC, n);
    int complexe = !svdDernierReel;
    svdCheminReel = 1;
    double ds = 0.0, im = 0.0;
    for (int k = 0; k < p; ++k) ds = fmax(ds, fabs(sR[k] - sC[k]));
    for (size_t k = 0; k < (size_t)m * p; ++k) im = fmax(im, fabs(cimag(U[k])));
    for (size_t k = 0; k < (size_t)n * p; ++k) im = fmax(im, fabs(cimag(V[k])));
    double rel = residu(m, n, A, m, sR, U, m, V, n) / normeF(m, n, A, m);
    double eu = ecartOrthonormal(m, p, U, m), ev = ecartOrthonormal(n, p, V, n);
    double val = fmax(fmax(rel, eu), ev);
    verifier(st1 == 0 && st2 == 0 && reel && complexe && im == 0.0
             && ds <= 100 * EPS * sR[0] && val < 1e-13, nom, fmax(val, ds / sR[0]));
    free(A); free(sR); free(sC); free(U); free(V); free(UC); free(VC);
}

static void testsCheminReel(void)
{
    testCheminReel(30, 30, "reel : 30x30, sigma = chemin complexe, U et V reels");
    testCheminReel(40, 25, "reel : 40x25 (m > n)");
    testCheminReel(25, 40, "reel : 25x40 (m < n, via A^T)");
    testCheminReel(400, 20, "reel : 400x20 (QR prealable)");
    testCheminReel(20, 400, "reel : 20x400 (QR prealable sur A^T)");
    testCheminReel(9, 1, "reel : une seule colonne 9x1");
    testCheminReel(1, 9, "reel : une seule ligne 1x9");

    /* U seul ou V seul, chemin reel : memes vecteurs que la SVD complete. */
    double complex *A = matriceAleatoire(9, 6, 0);
    double sa[6], sb[6], sc[6];
    double complex Ua[54], Va[36], Ub[54], Vc[36];
    svd(9, 6, A, 9, sa, Ua, 9, Va, 6);
    svd(9, 6, A, 9, sb, Ub, 9, NULL, 0);
    svd(9, 6, A, 9, sc, NULL, 0, Vc, 6);
    double dif = 0.0;
    for (int k = 0; k < 54; ++k) dif = fmax(dif, cabs(Ua[k] - Ub[k]));
    for (int k = 0; k < 36; ++k) dif = fmax(dif, cabs(Va[k] - Vc[k]));
    verifier(dif == 0.0, "reel : U seul / V seul identiques a la SVD complete", dif);
    free(A);

    /* lda > m, avec et sans QR prealable. */
    A = matriceAleatoire(12, 5, 0);
    testCas(8, 5, A, 12, "reel : lda > m (8x5 dans un tableau 12x5)", 1e-13); free(A);
    A = matriceAleatoire(60, 20, 0);
    testCas(50, 20, A, 60, "reel : QR prealable avec lda > m (50x20 dans 60x20)", 1e-13); free(A);

    /* Mise a l'echelle du reflecteur reel : sigma(c A) = c sigma(A). */
    {
        double complex *A0 = matriceAleatoire(12, 7, 0), *Ac = malloc(12 * 7 * sizeof *Ac);
        double s0[7], sc2[7], echelles[2] = {1e200, 1e-200}, err = 0.0;
        int st = svd(12, 7, A0, 12, s0, NULL, 0, NULL, 0);
        for (int t = 0; t < 2; ++t) {
            for (int k = 0; k < 12 * 7; ++k) Ac[k] = echelles[t] * A0[k];
            st |= svd(12, 7, Ac, 12, sc2, NULL, 0, NULL, 0);
            for (int k = 0; k < 7; ++k) err = fmax(err, fabs(sc2[k] / echelles[t] - s0[k]) / s0[0]);
        }
        verifier(st == 0 && svdDernierReel && err < 100 * EPS,
                 "reel : sigma(1e200 A) et sigma(1e-200 A) sans debordement", err);
        free(A0); free(Ac);
    }
}

int main(void)
{
    srand(1170u);
    printf("=== Etapes de l'algorithme de Golub-Kahan-Reinsch ===\n");
    testBidiagonalisation(7, 5, 1);
    testBidiagonalisation(5, 5, 1);
    testBidiagonalisation(40, 25, 0);
    testBidiagonalisation(9, 2, 1);
    testBidiagonalisation(6, 1, 1);
    testReelle();
    testGivensWilkinson();
    testsQR();
    printf("=== Fonction svd ===\n");
    testsSVD();
    printf("=== Chemin reel ===\n");
    testsCheminReel();
    printf(echec ? "\nCERTAINS TESTS ONT ECHOUE\n" : "\nTous les tests sont passes.\n");
    return echec;
}
