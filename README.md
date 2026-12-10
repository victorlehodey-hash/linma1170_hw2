# LINMA1170 – Devoir 2 : SVD d'une matrice pleine complexe et application

Implémentation en C99 de la fonction `svd` (signature imposée dans `include/svd.h`) par
l'algorithme de Golub–Kahan–Reinsch, sans BLAS ni LAPACK :

1. **Étape 1** : factorisation QR préalable de Householder si $m \gg n$, puis bidiagonalisation de Householder complexe (réflecteurs normalisés sans débordement, sans former $Q_B$ ni $P_B$) ;
2. **Étape 2** : passage à une bidiagonale réelle positive par matrices diagonales unitaires $D_L, D_R$ ;
3. **Étape 3** : itération QR implicite de Golub–Kahan en arithmétique réelle (mise à l'échelle par $\Vert{}B\Vert{}_\infty$, décalage de Wilkinson, déflation absolue, traitement du cas $d_k = 0$) ;
4. **Étape 4** : gestion du cas $m < n$ via $A^*$, signes, tri décroissant et assemblage par blocs de $U$ et $V$ (omis si `U == NULL` ou `V == NULL`).

**Chemin réel.** Si toutes les parties imaginaires de $A$ sont nulles, les étapes 1 et 4 se font en
arithmétique réelle (`src/1householderReel.c`) : à $n = 1000$, la bidiagonalisation est environ 2 fois
plus rapide et l'assemblage 1,7 fois. Les étapes 2 et 3 sont réelles dans les deux cas. Les sorties restent des
tableaux complexes, à parties imaginaires nulles. La variable globale `svdCheminReel = 0` force le
chemin complexe, pour comparer les deux.

**Comparaison à LAPACK.** `numpy.linalg.svd` appelle `gesdd` (diviser pour régner sur la bidiagonale).
L'algorithme de LAPACK le plus proche du nôtre est `gesvd`, qui utilise aussi l'itération QR de
Golub–Kahan (`scipy.linalg.svd(..., lapack_driver="gesvd")`). `make performances` mesure les deux.

**Application :** identification du scripteur d'un texte manuscrit par sous-espaces SVD (méthode
d'Eldén), testée sur nos propres pages manuscrites. Les tableaux et figures générés se trouvent
dans [`resultats/`](resultats/).

## Démarrage rapide

Dépendances : un compilateur C99 (`gcc` ou `clang`), `make`, Python 3 avec `numpy`, `matplotlib` et
`Pillow` (`pip install numpy matplotlib pillow`). `scipy` est facultatif : s'il est installé,
`make performances` ajoute la comparaison avec LAPACK `gesvd`. Pour `OMP=1` sous macOS avec `clang`,
il faut `libomp` (`brew install libomp`).

```bash
make                        # compile libsvd.so (ou libsvd.dylib sur macOS) + bin/test_svd, bin/test_etapes, bin/bench_svd
make clean && make NATIVE=1 # idem avec -march=native (plus rapide, non portable)
make clean && make OMP=1    # assemblage de U et V en parallèle (OpenMP) ; OMP_NUM_THREADS fixe le nombre de cœurs
make test                   # 51 tests unitaires (par étape et cas limites) + programme de test de l'énoncé
make bench                  # temps par étape en C seul (n = 100 ... 1000), matrices complexes puis réelles
make validation             # section 4 : resultats/validation.md et figures V2–V4        (~10 s)
make performances           # section 4 : resultats/performances.md et figures P1–P4      (~2–3 min)
make application            # section 5 : resultats/application.md et figures A1–A6       (~2 min)
make clean                  # supprime les fichiers compilés et les caches Python
```

Compilation directe du programme de test de l'énoncé (section 7) :

```bash
cc -std=c99 -O2 -Iinclude tests/test_svd.c src/*.c -lm -o test_svd
./test_svd 300 200
```

Appel depuis Python via `ctypes` :

```python
import sys; sys.path.insert(0, "scripts")
import interface

U, s, V = interface.svd(A)                 # SVD réduite : A = U diag(s) V^*
s = interface.svd(A, vecteurs=False)       # valeurs singulières seules (U = V = NULL)
U, s, _ = interface.svd(A, droite=False)   # V = NULL (coût réduit)
```

## Tester soi-même : qui a écrit cette page ?

```bash
make qui FICHIER="data/ecritures_tests/TestJean.pdf"
python3 scripts/qui_a_ecrit.py "data/ecritures_tests/TestJean.pdf" --k 16 --documents 2
```

Le script apprend un sous-espace SVD de dimension $k$ par scripteur sur les pages de
`data/ecritures/` (l'option `--documents N` limite le nombre de pages retenues par personne) :

- si la page testée figure déjà dans `data/ecritures/` (même empreinte SHA-256), elle est
  automatiquement **exclue de l'apprentissage** ;
- si la page testée correspond au texte commun (`*_commun.pdf`), l'ensemble de la session commune
  est exclu de l'apprentissage pour tous les scripteurs afin d'éviter tout biais lié au texte identique.

Le programme affiche le résidu moyen, le pourcentage de lignes et de fenêtres gagnées par chaque
scripteur, puis enregistre la visualisation annotée dans `resultats/qui_a_ecrit_<page>.png`.
Le classifieur choisit toujours parmi les scripteurs connus ; un écart relatif de résidu inférieur
à 1 % est signalé comme « décision peu sûre ».

## Organisation du projet

| Chemin | Contenu |
|---|---|
| `Makefile` | compilation (`libsvd.so`/`.dylib`, tests, benchmarks) et reproduction de tous les résultats |
| `include/svd.h` | signature imposée de `svd`, codes de retour, structure `StatsSVD` |
| `include/0chrono.h` | horloge monotone (`clock_gettime`) pour mesurer chaque étape |
| `src/1householder.c` | **étape 1** : réflecteurs complexes normalisés, `factoriserQR` ($m \gg n$), `bidiagonaliser`, `appliquerQB` et `appliquerPB` |
| `src/1householderReel.c` | **étape 1, chemin réel** : mêmes fonctions en arithmétique réelle, utilisées quand $A$ est réelle |
| `src/2bidiagReelle.c` | **étape 2** : phases unitaires $\pi_k, \chi_k$ ($D_L, D_R$) rendant $B$ réelle positive |
| `src/3qrBidiagonale.c` | **étape 3** : `givens`, `decalageWilkinson`, déflation absolue, cas $d_k = 0$ et pas de Golub–Kahan |
| `src/4svd.c` | **`svd`** : validation des arguments, aiguillage réel/complexe, cas $m < n$ via $A^*$, aiguillage QR préalable, **étape 4** (signes, tri, assemblage) |
| `tests/test_svd.c` | programme de test officiel de l'énoncé (section 7), inchangé |
| `tests/test_etapes.c` | 51 tests unitaires couvrant chaque étape, les cas particuliers et le chemin réel |
| `tests/bench_svd.c` | mesure des temps par étape en C (valeurs seules et SVD complète) |
| `scripts/interface.py` | interface Python (`ctypes`) vers `libsvd` (stockage Fortran par colonnes) |
| `scripts/outils.py` | générateurs de matrices de test et métriques d'erreur de la section 4 |
| `scripts/validation.py` | validation complète (matrices aléatoires, $\kappa_2 = 10^{14}$, $\sigma$ multiples, rang déficient, comparaison avec $A^*A$) |
| `scripts/performances.py` | complexité $\mathcal{O}(n^3)$ et $\mathcal{O}(mn^2)$, comparaison à LAPACK (1 cœur), temps par étape et pas GK/$\sigma$ |
| `scripts/ecriture.py` | prétraitement des scans (échelle 150 DPI, normalisation locale du fond, Otsu, normalisation du trait, lignes et fenêtres) |
| `scripts/application.py` | évaluation de l'identification du scripteur (validation croisée, transfert libre $\to$ commun, contrôles, figures A1–A6) |
| `scripts/qui_a_ecrit.py` | script de démonstration sur une page manuscrite quelconque |
| `data/ecritures/` | pages manuscrites d'apprentissage (un sous-dossier par scripteur : texte libre et `_commun`) |
| `data/ecritures_tests/` | page manuscrite hors apprentissage (`TestJean.pdf`) pour tester `make qui` |
| `resultats/` | tableaux récapitulatifs (`validation.md`, `performances.md`, `application.md`) et figures (`figures/*.png`) |

## Ajouter un scripteur

Créer un sous-dossier sans accent dans `data/ecritures/` (par exemple `data/ecritures/Alice/`) et y
déposer des scans PDF (Genius Scan) ou des images PNG/JPG A4. Le nom du dossier identifie le
scripteur, et le suffixe `_commun` désigne la page de texte commun. Relancer ensuite `make application`.

Les pages sont automatiquement ramenées à une échelle physique commune (150 DPI) et corrigées pour
les variations d'éclairage local. Les lignes d'une feuille à carreaux ou lignée (droites horizontales
et verticales de plus de 2 cm) sont effacées, sans couper les traits d'écriture qui les croisent.

## Codes de retour de `svd`

- `0` : succès ;
- `-1` : arguments invalides ($m < 1$, $n < 1$, `A == NULL`, `s == NULL`, `lda < m`, `ldu < m` si `U != NULL`, `ldv < n` si `V != NULL`, ou un coefficient de $A$ non fini : NaN ou infini) ;
- `1` : non-convergence au-delà de $30 \cdot \min(m, n)$ pas de Golub–Kahan ;
- `2` : échec d'allocation mémoire.