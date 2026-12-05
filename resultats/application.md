# Application – qui a écrit ? (identification du scripteur par sous-espaces SVD)

Machine : Linux-6.18.58.1-microsoft-standard-WSL2-x86_64-with-glibc2.39, numpy 1.26.4.

Fenêtres 48×96 pixels à 150 points par pouce (8 mm × 16 mm), pas de 8 pixels, réduites en 16×32 : vecteurs de R^512.

| Scripteur | lignes (libre) | fenêtres (libre) | lignes (commun) | fenêtres (commun) |
|---|---|---|---|---|
| Henry | 31 | 1278 | 17 | 1380 |
| Jean | 41 | 3830 | 19 | 1828 |
| Jérome | 16 | 930 | 16 | 1631 |
| Victor | 13 | 1515 | 15 | 1874 |

## Vérification de notre svd (numpy.linalg.svd comme référence, pages libres)

| Scripteur | D_i | max|Δσ|/σ₁ | ‖P_k − P_k^ref‖₂ (k = 16) | σ_k/σ_{k+1} | notre svd (s) | numpy (s) |
|---|---|---|---|---|---|---|
| Henry | 512×1278 | 1.3e-15 | 1.8e-14 | 1.022 | 3.07 | 0.72 |
| Jean | 512×3830 | 7.6e-16 | 2.4e-14 | 1.016 | 6.25 | 1.96 |
| Jérome | 512×930 | 1.5e-15 | 2.7e-14 | 1.027 | 2.78 | 0.57 |
| Victor | 512×1515 | 1.1e-15 | 5.5e-13 | 1.005 | 3.13 | 0.80 |

## Test 1 – texte libre : exactitude équilibrée selon k (validation croisée, 5 plis)

| k | 1 fenêtre (1.6 cm) | 8 fenêtres (2.6 cm) | 32 fenêtres (5.8 cm) | ligne entière |
|---|---|---|---|---|
| 1 | 0.491 | 0.536 | 0.639 | 0.722 |
| 2 | 0.477 | 0.532 | 0.653 | 0.713 |
| 4 | 0.506 | 0.587 | 0.728 | 0.861 |
| 8 | 0.535 | 0.650 | 0.822 | 0.892 |
| 16 | 0.582 | 0.673 | 0.843 | 0.926 |
| 32 | 0.564 | 0.659 | 0.808 | 0.857 |
| 64 | 0.561 | 0.640 | 0.754 | 0.768 |

## Tous les tests selon la longueur de texte (k = 16)

| longueur (cm) | 1. texte libre, validation croisée (hasard 25 %) | 2. texte commun, validation croisée (hasard 25 %) | 3. appris sur libre, testé sur commun (hasard 25 %) | contrôle : encre brute (stylo conservé) (hasard 25 %) | contrôle : étiquettes mélangées (hasard 25 %) | 1. avec numpy comme SVD |
|---|---|---|---|---|---|---|
| 1.6 | 0.582 | 0.559 | 0.514 | 0.573 | 0.251 | 0.582 |
| 1.8 | 0.607 | 0.579 | 0.533 | 0.601 | 0.245 | 0.607 |
| 2.0 | 0.626 | 0.598 | 0.563 | 0.619 | 0.247 | 0.626 |
| 2.6 | 0.673 | 0.650 | 0.572 | 0.684 | 0.254 | 0.673 |
| 3.7 | 0.745 | 0.739 | 0.637 | 0.764 | 0.247 | 0.745 |
| 5.8 | 0.843 | 0.808 | 0.746 | 0.824 | 0.236 | 0.843 |
| 10.2 | 0.972 | 0.829 | 0.789 | 0.965 | 0.241 | 0.972 |
| ligne entière | 0.926 | 0.882 | 0.765 | 0.861 | 0.296 | 0.926 |

Décisions identiques avec notre svd et avec numpy : 100.00 % des fenêtres.
Textes communs disponibles : Henry, Jean, Jérome, Victor.
Un segment de g fenêtres n'existe que sur une ligne assez longue : pour les grands g, les lignes courtes (titres, fins de paragraphe) sont exclues, d'où un score parfois supérieur à « ligne entière ».
