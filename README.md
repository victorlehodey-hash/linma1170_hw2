# LINMA1170 - Devoir 2 : SVD d'une matrice complexe

Groupe 4 : Henry, Jean, Jérôme et Victor.

On a codé en C la fonction `svd` demandée dans l'énoncé (signature dans `include/svd.h`), sans BLAS
ni LAPACK. On l'a ensuite utilisée pour une application : reconnaître lequel de nous quatre a écrit
un texte à la main.

Toutes les commandes ci-dessous se lancent depuis le dossier `linma1170_hw2`.

## L'algorithme

On suit l'algorithme de Golub-Kahan-Reinsch de l'énoncé (section 3.2), avec un fichier par étape :

1. `src/1householder.c` : on ramène A à une matrice bidiagonale B avec des réflecteurs de
   Householder, à gauche et à droite.
2. `src/2bidiagReelle.c` : on rend B réelle et positive en multipliant ses lignes et ses colonnes
   par des nombres de module 1.
3. `src/3qrBidiagonale.c` : on applique l'itération QR avec décalage de Wilkinson à B, avec des
   rotations de Givens, jusqu'à ce qu'elle soit diagonale.
4. `src/4svd.c` : la fonction `svd` elle-même. Elle vérifie les arguments, traite le cas m < n (on
   travaille alors sur A*), remet les valeurs singulières positives et dans l'ordre décroissant, puis
   reconstruit U et V.

Quelques choix en plus :

- si m est beaucoup plus grand que n, on fait d'abord une factorisation QR de A et on calcule la
  SVD de R, qui est plus petite ;
- si U ou V vaut NULL, on ne les calcule pas, ce qui va environ 3 fois plus vite pour les valeurs
  seules ;
- si A est réelle, les étapes 1 et 4 se font avec des `double` au lieu de `double complex`
  (`src/1householderReel.c`), environ 2 fois plus vite. Mettre la variable `svdCheminReel` à 0
  force le chemin complexe, ce qui sert à comparer les deux.

Les explications détaillées (pourquoi chaque choix, interprétation des résultats) sont dans
`docs/notes_theoriques.md`.

## Ce qu'il faut installer

- un compilateur C (`gcc` ou `clang`) et `make` ;
- Python 3 avec numpy, matplotlib et Pillow : `pip install numpy matplotlib pillow` ;
- scipy, seulement pour la comparaison avec LAPACK `gesvd` dans `make performances` (sans scipy,
  cette comparaison est simplement sautée).

## Compiler et tester

```bash
make          # compile libsvd.so (libsvd.dylib sur Mac) et les programmes de test dans bin/
make test     # nos 51 tests + le programme de test de l'énoncé sur plusieurs tailles
make clean    # supprime tout ce qui a été compilé
```

`make NATIVE=1` compile avec `-march=native` : c'est un peu plus rapide, mais l'exécutable ne
marche alors que sur ce type de processeur.

Le programme de test de l'énoncé (section 7) se compile aussi à la main :

```bash
cc -std=c99 -O2 -Iinclude tests/test_svd.c src/*.c -lm -o test_svd
./test_svd 300 200
```

## Refaire les résultats et les figures

Chaque commande écrit un tableau dans `resultats/` et ses figures dans `resultats/figures/`.

| Commande | Ce que ça fait | Durée |
|---|---|---|
| `make validation` | section 4 : erreurs sur toutes les matrices de test et comparaison avec A*A (`validation.md`, figures V2 à V4) | environ 10 s |
| `make performances` | section 4 : temps jusqu'à n = 1000, comparaison avec numpy et gesvd (`performances.md`, figures P1 à P4) | 2 à 3 min |
| `make application` | section 5 : tous les tests de l'application (`application.md`, figures A1 à A6) | environ 2 min |
| `make bench` | temps de chaque étape, en C uniquement | quelques secondes |

Nos chiffres ont été mesurés sur Linux. Notre code n'utilise qu'un seul cœur, donc on a aussi limité
LAPACK à un cœur pour comparer. Sur une autre machine, les temps changent, mais pas les conclusions.

## Utiliser notre SVD depuis Python

`scripts/interface.py` appelle notre bibliothèque avec `ctypes`, comme l'interface du TP sur les
matrices creuses. Il faut avoir lancé `make` avant.

```python
import sys; sys.path.insert(0, "scripts")
import interface

U, s, V = interface.svd(A)                 # A = U diag(s) V*
s = interface.svd(A, vecteurs=False)       # seulement les valeurs singulières
U, s, _ = interface.svd(A, droite=False)   # sans calculer V
```

## L'application : qui a écrit ?

L'idée vient du livre d'Eldén (reconnaissance de chiffres manuscrits), qu'on a appliquée aux
personnes plutôt qu'aux chiffres :

1. on découpe les pages de chaque personne en petites fenêtres de 2 à 3 lettres ;
2. chaque fenêtre devient une colonne, et toutes les fenêtres de la personne i forment une matrice D_i ;
3. on garde les 16 premiers vecteurs singuliers à gauche de D_i ;
4. pour une écriture inconnue, on regarde de quel sous-espace elle est la plus proche (résidu de
   moindres carrés).

Nos pages sont dans `data/ecritures/<Prénom>/` : `Prénom.pdf` est un texte libre, et
`Prénom_commun.pdf` est le même texte recopié par les quatre. Le prétraitement est dans
`scripts/ecriture.py` : mise à la même échelle, passage en noir et blanc, même épaisseur de trait
pour tout le monde, puis découpage en lignes et en fenêtres. L'évaluation complète est dans
`scripts/application.py`.

### Tester sur une page

```bash
make qui FICHIER="data/ecritures_tests/TestJean.pdf"
```

ou directement, avec des options :

```bash
python3 scripts/qui_a_ecrit.py "data/ecritures_tests/TestJean.pdf" --k 16 --documents 2
```

- `--k` : nombre de vecteurs singuliers gardés par personne (16 par défaut) ;
- `--documents N` : nombre maximum de pages par personne pour l'apprentissage ;
- `--sans-figure` : ne pas enregistrer l'image.

Le script affiche, pour chaque personne, le résidu moyen et le pourcentage de lignes et de fenêtres
qu'elle « gagne », puis qui a écrit la page selon lui. Il enregistre aussi une image dans
`resultats/qui_a_ecrit_<page>.png`, où chaque fenêtre est coloriée selon la personne choisie.

Quelques précisions :

- si la page testée est déjà dans `data/ecritures/`, elle est retirée de l'apprentissage, pour ne
  pas tester sur ce qu'on a appris ;
- si c'est une page de texte commun, on retire tous les textes communs de l'apprentissage, pour que
  le texte identique ne l'aide pas ;
- le programme choisit toujours une des personnes connues : il ne sait pas dire « quelqu'un
  d'autre ». Si les deux meilleurs résidus sont à moins de 1 % l'un de l'autre, il prévient que la
  décision est peu sûre.

D'autres pages de test se trouvent dans `data/ecritures_tests/`.

### Ajouter quelqu'un

Créer un dossier sans accent dans `data/ecritures/` (par exemple `data/ecritures/Alice/`) et y mettre
ses pages scannées : PDF de Genius Scan, ou PNG/JPG d'une page A4. Le nom du dossier donne le nom de
la personne, et un fichier dont le nom finit par `_commun` compte comme texte commun. Relancer ensuite
`make application`.

## Les fichiers

- `include/` : les en-têtes ; `svd.h` contient la signature imposée et les codes de retour.
- `src/` : la SVD, avec un fichier par étape (voir « L'algorithme »).
- `tests/test_svd.c` : le programme de test de l'énoncé, sans modification.
- `tests/test_etapes.c` : nos tests, étape par étape et sur les cas limites.
- `tests/bench_svd.c` : le temps de chaque étape.
- `scripts/interface.py` : l'appel de notre SVD depuis Python.
- `scripts/outils.py` : les matrices de test et les mesures d'erreur de la section 4.
- `scripts/validation.py` et `scripts/performances.py` : la section 4.
- `scripts/ecriture.py`, `scripts/application.py` et `scripts/qui_a_ecrit.py` : l'application.
- `data/` : nos pages manuscrites.
- `resultats/` : les tableaux et les figures.
- `docs/notes_theoriques.md` : nos notes sur la théorie et les résultats.

## Codes de retour de `svd`

- `0` : tout s'est bien passé ;
- `-1` : arguments invalides (m < 1, n < 1, A ou s vaut NULL, lda < m, ldu < m ou ldv < n quand U ou
  V est demandé, ou un NaN ou un infini dans A) ;
- `1` : pas de convergence après 30 · min(m, n) pas de Golub-Kahan ;
- `2` : plus assez de mémoire.
