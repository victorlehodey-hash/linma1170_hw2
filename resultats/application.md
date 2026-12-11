# Application – qui a écrit ? (identification du scripteur par sous-espaces SVD)

Machine : Linux-6.18.58.1-microsoft-standard-WSL2-x86_64-with-glibc2.39, numpy 1.26.4.

Fenêtres 48×96 pixels à 150 points par pouce (8 mm × 16 mm), pas de 8 pixels, réduites en 16×32 : vecteurs de R^512.

| Scripteur | lignes (libre) | fenêtres (libre) | lignes (commun) | fenêtres (commun) |
|---|---|---|---|---|
| Henry | 31 | 1276 | 17 | 1380 |
| Jean | 17 | 1708 | 19 | 1828 |
| Jerome | 16 | 930 | 16 | 1631 |
| Victor | 13 | 1515 | 15 | 1874 |

## Vérification de notre svd (numpy.linalg.svd comme référence, pages libres)

| Scripteur | D_i | max|Δσ|/σ₁ | ‖P_k − P_k^ref‖₂ (k = 16) | σ_k/σ_{k+1} | notre svd (s) | numpy (s) |
|---|---|---|---|---|---|---|
| Henry | 512×1276 | 1.1e-15 | 1.7e-14 | 1.023 | 1.14 | 0.73 |
| Jean | 512×1708 | 9.3e-16 | 1.0e-13 | 1.008 | 1.10 | 0.97 |
| Jerome | 512×930 | 1.0e-15 | 1.8e-14 | 1.027 | 0.76 | 0.58 |
| Victor | 512×1515 | 1.4e-15 | 2.5e-14 | 1.005 | 0.95 | 0.84 |

## Test 1 – texte libre : exactitude équilibrée selon k (validation croisée, 5 plis)

| k | 1 fenêtre (1.6 cm) | 8 fenêtres (2.6 cm) | 32 fenêtres (5.8 cm) | ligne entière |
|---|---|---|---|---|
| 1 | 0.534 | 0.582 | 0.741 | 0.836 |
| 2 | 0.498 | 0.578 | 0.712 | 0.697 |
| 4 | 0.539 | 0.624 | 0.809 | 0.884 |
| 8 | 0.584 | 0.669 | 0.903 | 0.923 |
| 16 | 0.607 | 0.704 | 0.932 | 0.915 |
| 32 | 0.593 | 0.691 | 0.893 | 0.860 |
| 64 | 0.599 | 0.687 | 0.835 | 0.876 |

## Tous les tests selon la longueur de texte (k = 16)

| longueur (cm) | 1. texte libre, validation croisée (hasard 25 %) | 2. texte commun, validation croisée (hasard 25 %) | 3. appris sur libre, testé sur commun (hasard 25 %) | contrôle : encre brute (stylo conservé) (hasard 25 %) | contrôle : étiquettes mélangées (hasard 25 %) | 1. avec numpy comme SVD |
|---|---|---|---|---|---|---|
| 1.6 | 0.607 | 0.559 | 0.523 | 0.615 | 0.198 | 0.607 |
| 1.8 | 0.635 | 0.579 | 0.550 | 0.629 | 0.196 | 0.635 |
| 2.0 | 0.654 | 0.598 | 0.567 | 0.671 | 0.196 | 0.654 |
| 2.6 | 0.704 | 0.650 | 0.578 | 0.721 | 0.171 | 0.704 |
| 3.7 | 0.768 | 0.739 | 0.641 | 0.805 | 0.168 | 0.768 |
| 5.8 | 0.932 | 0.808 | 0.734 | 0.885 | 0.153 | 0.932 |
| 10.2 | 0.956 | 0.829 | 0.773 | 1.000 | 0.164 | 0.956 |
| ligne entière | 0.915 | 0.882 | 0.759 | 0.923 | 0.207 | 0.915 |

Décisions identiques avec notre svd et avec numpy : 100.00 % des fenêtres.
Textes communs disponibles : Henry, Jean, Jerome, Victor.
Un segment de g fenêtres n'existe que sur une ligne assez longue : pour les grands g, les lignes courtes (titres, fins de paragraphe) sont exclues, d'où un score parfois supérieur à « ligne entière ».
