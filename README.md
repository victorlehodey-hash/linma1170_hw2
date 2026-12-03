# LINMA1170 – Devoir 2 : SVD d'une matrice pleine complexe et application

Fonction `svd` (signature imposée, `include/svd.h`) : algorithme de Golub–Kahan–Reinsch, entièrement
codé en C, sans BLAS ni LAPACK.

bidiagonalisation de Householder complexe → bidiagonale rendue réelle → itération QR implicite de
Golub–Kahan (décalage de Wilkinson, déflation, cas d_k = 0) → signes, tri, assemblage de U et V.

Application : **qui de nous a écrit ce texte ?** Identification du scripteur par sous-espaces SVD,
sur nos propres pages manuscrites.

Les justifications, les sources (CM, TP, énoncé) et l'interprétation des résultats sont dans
[`docs/notes_theoriques.md`](docs/notes_theoriques.md). Les tableaux et figures sont dans
[`resultats/`](resultats/).

## Démarrage rapide

Dépendances : un compilateur C99 (`gcc` ou `clang`), `make`, Python 3 avec numpy, matplotlib et
Pillow (`pip install numpy matplotlib pillow`).

```bash
make                  # libsvd.so (libsvd.dylib sous macOS) + bin/test_svd, bin/test_etapes, bin/bench_svd
make clean && make NATIVE=1   # idem, optimise pour ce processeur (-march=native) : plus rapide, non portable
make test             # 39 tests unitaires (un par étape) + programme de test de l'énoncé
make bench            # temps par étape en C, n = 100 ... 1000
make validation       # section 4 : resultats/validation.md, figures V2–V4          (~10 s)
make performances     # section 4 : resultats/performances.md, figures P1–P4        (~1 min)
make application      # section 5 : resultats/application.md, figures A1–A6         (~2 min)
```

Programme de test de l'énoncé seul, avec la commande de l'énoncé :

```bash
cc -std=c99 -O2 -Iinclude tests/test_svd.c src/*.c -lm -o test_svd
./test_svd 300 200
```

Appel depuis Python (ctypes, comme dans `TP_CSR/interface.py`) :

```python
import sys; sys.path.insert(0, "scripts")
import interface
U, s, V = interface.svd(A)                 # A = U diag(s) V^*
s = interface.svd(A, vecteurs=False)       # valeurs seules : U = V = NULL
U, s, _ = interface.svd(A, droite=False)   # V = NULL
```

## Tester soi-même : qui a écrit cette page ?

```bash
python3 scripts/qui_a_ecrit.py "chemin/vers/page.pdf"     # ou : make qui FICHIER="chemin/vers/page.pdf"
python3 scripts/qui_a_ecrit.py "chemin/vers/page.pdf" --documents 2
```

Le programme apprend un sous-espace par personne sur les pages de `data/ecritures/`. Par défaut,
toutes les pages sont utilisées ; `--documents N` limite l'apprentissage aux N premières pages
de chaque personne (après exclusion de la page testée si elle est déjà dans les données).
Si la page testée s'y trouve déjà (même fichier), elle est **exclue de l'apprentissage** : on ne
teste jamais sur ce qu'on a appris. Il affiche ensuite, pour chaque personne, le résidu moyen, le
pourcentage de lignes et de fenêtres « gagnées », et sa décision. Il produit aussi
`resultats/qui_a_ecrit_<page>.png`, où chaque fenêtre est coloriée selon la personne reconnue.

Le classifieur répond toujours par l'une des personnes connues, même si la page vient de quelqu'un
d'autre. Un écart de résidu inférieur à 1 % est signalé comme « décision peu sûre ».

## Organisation

| Fichier | Contenu |
|---|---|
| `include/svd.h` | signature imposée, codes de retour, statistiques du dernier appel (temps par étape, nombre de pas) |
| `src/1householder.c` | **étape 1** : réflecteurs complexes, `bidiagonaliser`, `appliquerQB` / `appliquerPB` (assemblage par blocs sans former Q_B ni P_B), `factoriserQR` (QR préalable si m ≫ n) |
| `src/2bidiagReelle.c` | **étape 2** : phases π_k, χ_k (D_L, D_R) |
| `src/3qrBidiagonale.c` | **étape 3** : `givens`, `decalageWilkinson`, déflation, cas d_k = 0, pas de Golub–Kahan |
| `src/4svd.c` | **`svd`** : arguments, cas m < n (via A^*), QR préalable si m ≫ n, allocations, **étape 4** (signes, tri, assemblage) |
| `include/0chrono.h` | horloge monotone (repris du Devoir 1) |
| `tests/test_etapes.c` | un test par étape + cas particuliers de `svd` (39 tests) |
| `tests/test_svd.c` | programme de test de l'énoncé (section 7), inchangé |
| `tests/bench_svd.c` | temps par étape, valeurs seules ou SVD complète |
| `scripts/interface.py` | appel de `svd` depuis Python (ctypes) |
| `scripts/outils.py` | générateurs de matrices de test, mesures de la section 4 |
| `scripts/validation.py` | section 4 : tableau des matrices de test, croissance avec n, comparaison avec A^*A |
| `scripts/performances.py` | section 4 : O(n³), valeurs seules ou complète, LAPACK, répartition par étape, pas de Golub–Kahan |
| `scripts/ecriture.py` | prétraitement des pages manuscrites (lecture, binarisation, épaisseur du trait, lignes, fenêtres) |
| `scripts/application.py` | section 5 : identification du scripteur, validation croisée, contrôles, figures |
| `scripts/qui_a_ecrit.py` | démonstration : qui a écrit une page donnée ? |
| `data/ecritures/` | pages scannées, rangées dans un sous-dossier par scripteur |
| `docs/notes_theoriques.md` | justification de chaque choix, sources, interprétation, questions d'oral |

## Ajouter un scripteur

Déposer les pages dans un sous-dossier par personne, par exemple `data/ecritures/Victor/jean.pdf` :
le dossier `Victor` indique le scripteur, quel que soit le nom du fichier. Le suffixe `_commun`
désigne une page de texte commun. Les fichiers peuvent être des scans Genius Scan (PDF contenant une
image JPEG) ou des images PNG/JPG d'une page A4. Puis lancer `make application`.

Les pages sont remises à la même échelle physique (150 points par pouce) quelle que soit la
résolution du scan, et le fond est normalisé localement, ce qui gère les scans mal éclairés.

## Codes de retour de `svd`

`0` succès ; `-1` arguments invalides (m, n < 1, lda < m, ldu < m ou ldv < n alors que U/V ≠ NULL,
A ou s NULL) ; `1` pas de convergence (plus de 30·min(m, n) pas de Golub–Kahan au total, soit 30 par valeur singulière en moyenne) ;
`2` allocation impossible.
