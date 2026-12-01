# Application – qui a écrit ? (identification du scripteur par sous-espaces SVD)

Machine : Linux-6.18.44-fc-v1045-x86_64-with-glibc2.39, numpy 2.5.3.

Fenêtres 48×96 pixels à 150 points par pouce (8 mm × 16 mm), pas de 8 pixels, réduites en 16×32 : vecteurs de R^512.

| Scripteur | lignes (libre) | fenêtres (libre) | lignes (commun) | fenêtres (commun) |
|---|---|---|---|---|
| Henry | 31 | 1277 | — | — |
| Jean | 17 | 1660 | 19 | 1821 |
| Jerome | 16 | 930 | — | — |
| Victor | 13 | 1515 | 15 | 1873 |

## Vérification de notre svd (numpy.linalg.svd comme référence, pages libres)

| Scripteur | D_i | max|Δσ|/σ₁ | ‖P_k − P_k^ref‖₂ (k = 16) | σ_k/σ_{k+1} | notre svd (s) | numpy (s) |
|---|---|---|---|---|---|---|
| Henry | 512×1277 | 1.5e-15 | 1.9e-13 | 1.025 | 2.47 | 1.78 |
| Jean | 512×3750 | 2.3e-15 | 1.4e-14 | 1.017 | 6.77 | 9.54 |
| Jérome | 512×930 | 1.2e-15 | 4.8e-14 | 1.021 | 1.94 | 8.45 |
| Victor | 512×1515 | 1.1e-15 | 5.0e-14 | 1.018 | 2.98 | 3.36 |

## Test 1 – texte libre : exactitude équilibrée selon k (validation croisée, 5 plis)

| k | 1 fenêtre (1.6 cm) | 8 fenêtres (2.6 cm) | 32 fenêtres (5.8 cm) | ligne entière |
|---|---|---|---|---|
| 1 | 0.432 | 0.430 | 0.477 | 0.708 |
| 2 | 0.500 | 0.522 | 0.601 | 0.816 |
| 4 | 0.456 | 0.539 | 0.658 | 0.834 |
| 8 | 0.536 | 0.595 | 0.731 | 0.909 |
| 16 | 0.570 | 0.649 | 0.805 | 0.908 |
| 32 | 0.577 | 0.636 | 0.813 | 0.877 |
| 64 | 0.588 | 0.637 | 0.762 | 0.823 |

## Tous les tests selon la longueur de texte (k = 16)

| longueur (cm) | 1. texte libre, validation croisée (hasard 25 %) | 2. texte commun, validation croisée (hasard 50 %) | 3. appris sur libre, testé sur commun (hasard 25 %) | contrôle : encre brute (stylo conservé) (hasard 25 %) | contrôle : étiquettes mélangées (hasard 25 %) | 1. avec numpy comme SVD |
|---|---|---|---|---|---|---|
| 1.6 | 0.570 | 0.712 | 0.449 | 0.582 | 0.243 | 0.570 |
| 1.8 | 0.588 | 0.722 | 0.458 | 0.596 | 0.243 | 0.588 |
| 2.0 | 0.607 | 0.738 | 0.461 | 0.610 | 0.235 | 0.607 |
| 2.6 | 0.649 | 0.775 | 0.466 | 0.658 | 0.254 | 0.649 |
| 3.7 | 0.699 | 0.838 | 0.505 | 0.689 | 0.235 | 0.699 |
| 5.8 | 0.805 | 0.873 | 0.578 | 0.779 | 0.260 | 0.805 |
| 10.2 | 0.965 | 0.979 | 0.656 | 0.984 | 0.264 | 0.965 |
| ligne entière | 0.908 | 1.000 | 0.761 | 0.849 | 0.266 | 0.908 |

Décisions identiques avec notre svd et avec numpy : 100.00 % des fenêtres.
Textes communs disponibles : Jean, Victor.
Un segment de g fenêtres n'existe que sur une ligne assez longue : pour les grands g, les lignes courtes (titres, fins de paragraphe) sont exclues, d'où un score parfois supérieur à « ligne entière ».
