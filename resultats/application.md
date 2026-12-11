# Application – qui a écrit ? (identification du scripteur par sous-espaces SVD)

Machine : Linux-6.6.87.2-microsoft-standard-WSL2-x86_64-with-glibc2.39, numpy 1.26.4.

Fenêtres 48×96 pixels à 150 points par pouce (8 mm × 16 mm), pas de 8 pixels, réduites en 16×32 : vecteurs de R^512.

| Scripteur | lignes (libre) | fenêtres (libre) | lignes (commun) | fenêtres (commun) |
|---|---|---|---|---|
| Henry | 31 | 1278 | 17 | 1380 |
| Jean | 17 | 1720 | 19 | 1828 |
| Jerome | 16 | 930 | 16 | 1631 |
| Victor | 13 | 1515 | 15 | 1874 |

## Vérification de notre svd (numpy.linalg.svd comme référence, pages libres)

| Scripteur | D_i | max|Δσ|/σ₁ | ‖P_k − P_k^ref‖₂ (k = 16) | σ_k/σ_{k+1} | notre svd (s) | numpy (s) |
|---|---|---|---|---|---|---|
| Henry | 512×1278 | 1.2e-15 | 2.2e-14 | 1.022 | 0.33 | 1.04 |
| Jean | 512×1720 | 8.0e-16 | 4.4e-14 | 1.006 | 0.34 | 1.11 |
| Jerome | 512×930 | 1.0e-15 | 2.1e-14 | 1.027 | 0.28 | 0.71 |
| Victor | 512×1515 | 1.4e-15 | 7.4e-13 | 1.004 | 0.37 | 1.07 |

## Test 1 – texte libre : exactitude équilibrée selon k (validation croisée, 5 plis)

| k | 1 fenêtre (1.6 cm) | 8 fenêtres (2.6 cm) | 32 fenêtres (5.8 cm) | ligne entière |
|---|---|---|---|---|
| 1 | 0.533 | 0.576 | 0.748 | 0.828 |
| 2 | 0.491 | 0.575 | 0.709 | 0.705 |
| 4 | 0.535 | 0.620 | 0.790 | 0.860 |
| 8 | 0.579 | 0.682 | 0.904 | 0.923 |
| 16 | 0.601 | 0.685 | 0.890 | 0.915 |
| 32 | 0.588 | 0.691 | 0.879 | 0.852 |
| 64 | 0.596 | 0.694 | 0.808 | 0.876 |

## Test 1 bis – k jusqu'à 512 (figure A7)

Même validation croisée que le test 1. Au-delà du pic, chaque sous-espace approche aussi l'écriture des autres ; à k = 512, U_k U_kᵀ = I : tous les résidus sont nuls et la décision tombe au hasard.

| k | 1 fenêtre | 8 fenêtres | 32 fenêtres | ligne entière |
|---|---|---|---|---|
| 1 | 0.533 | 0.576 | 0.748 | 0.828 |
| 4 | 0.535 | 0.620 | 0.790 | 0.860 |
| 16 | 0.601 | 0.685 | 0.890 | 0.915 |
| 64 | 0.596 | 0.694 | 0.808 | 0.876 |
| 128 | 0.564 | 0.642 | 0.718 | 0.744 |
| 256 | 0.521 | 0.584 | 0.658 | 0.673 |
| 384 | 0.498 | 0.530 | 0.669 | 0.597 |
| 500 | 0.391 | 0.433 | 0.537 | 0.541 |
| 511 | 0.305 | 0.365 | 0.451 | 0.575 |
| 512 | 0.258 | 0.236 | 0.235 | 0.244 |
| meilleur k | 14 (0.615) | 14 (0.725) | 17 (0.921) | 14 (0.939) |

## Tous les tests selon la longueur de texte (k = 16)

| longueur (cm) | 1. texte libre, validation croisée (hasard 25 %) | 2. texte commun, validation croisée (hasard 25 %) | 3. appris sur libre, testé sur commun (hasard 25 %) | contrôle : encre brute (stylo conservé) (hasard 25 %) | contrôle : étiquettes mélangées (hasard 25 %) | 1. avec numpy comme SVD |
|---|---|---|---|---|---|---|
| 1.6 | 0.601 | 0.559 | 0.521 | 0.603 | 0.198 | 0.601 |
| 1.8 | 0.628 | 0.579 | 0.544 | 0.622 | 0.194 | 0.628 |
| 2.0 | 0.647 | 0.598 | 0.563 | 0.657 | 0.200 | 0.647 |
| 2.6 | 0.685 | 0.650 | 0.579 | 0.701 | 0.175 | 0.685 |
| 3.7 | 0.764 | 0.739 | 0.639 | 0.805 | 0.150 | 0.764 |
| 5.8 | 0.890 | 0.808 | 0.742 | 0.888 | 0.138 | 0.890 |
| 10.2 | 0.956 | 0.829 | 0.791 | 1.000 | 0.164 | 0.956 |
| ligne entière | 0.915 | 0.882 | 0.789 | 0.915 | 0.214 | 0.915 |

Décisions identiques avec notre svd et avec numpy : 100.00 % des fenêtres.
Textes communs disponibles : Henry, Jean, Jerome, Victor.
Un segment de g fenêtres n'existe que sur une ligne assez longue : pour les grands g, les lignes courtes (titres, fins de paragraphe) sont exclues, d'où un score parfois supérieur à « ligne entière ».
