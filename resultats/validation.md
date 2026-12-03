# Validation (section 4)

Toutes les quantités sont celles de l'énoncé ; « LAPACK » = `numpy.linalg.svd` sur la même matrice. Référence pour Δσ : σ exactes par construction quand elles sont connues, sinon celles de LAPACK. ε = 2,2e-16.

Machine : Linux-6.18.44-fc-v1157-x86_64-with-glibc2.39, Python 3.13.18, numpy 2.5.3.

## V1 – matrices de test

| Matrice | Taille | Residu | ‖U*U−I‖ | ‖V*V−I‖ | max|Δσ|/σ₁ | LAPACK residu | LAPACK ‖U*U−I‖ | LAPACK ‖V*V−I‖ | LAPACK max|Δσ|/σ₁ | pas GK | Remarque |
|---|---|---|---|---|---|---|---|---|---|---|---|
| aleatoire carree | 300x300 C | 5.3e-15 | 6.6e-14 | 6.6e-14 | 6.3e-15 | 2.7e-15 | 4.3e-14 | 4.3e-14 | 0.0e+00 | 477 |  |
| aleatoire carree reelle | 300x300 R | 4.9e-15 | 6.2e-14 | 6.3e-14 | 3.2e-15 | 2.5e-15 | 4.1e-14 | 4.0e-14 | 0.0e+00 | 479 |  |
| m > n | 400x150 C | 4.0e-15 | 3.6e-14 | 3.8e-14 | 3.8e-15 | 2.8e-15 | 2.8e-14 | 2.7e-14 | 0.0e+00 | 283 |  |
| m < n | 150x400 C | 4.2e-15 | 3.8e-14 | 3.6e-14 | 2.2e-15 | 2.9e-15 | 2.8e-14 | 2.9e-14 | 0.0e+00 | 280 |  |
| m >> n | 3000x20 C | 2.0e-15 | 7.9e-15 | 8.0e-15 | 1.7e-15 | 1.7e-15 | 6.1e-15 | 7.0e-15 | 0.0e+00 | 41 |  |
| m << n, reelle | 20x3000 R | 1.4e-15 | 5.8e-15 | 7.5e-15 | 1.7e-15 | 2.5e-15 | 5.3e-15 | 5.2e-15 | 0.0e+00 | 42 |  |
| une seule ligne | 1x500 C | 2.0e-16 | 0.0e+00 | 3.3e-16 | 1.1e-16 | 1.3e-16 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0 |  |
| une seule colonne | 500x1 C | 2.9e-16 | 4.4e-16 | 0.0e+00 | 5.7e-16 | 1.2e-16 | 1.1e-16 | 0.0e+00 | 0.0e+00 | 0 |  |
| sigma geometriques, kappa = 1e+04 | 200x120 C | 3.6e-15 | 2.7e-14 | 2.8e-14 | 3.4e-15 | 2.1e-15 | 1.7e-14 | 1.8e-14 | 5.6e-16 | 138 |  |
| sigma geometriques, kappa = 1e+08 | 200x120 C | 5.5e-15 | 2.5e-14 | 2.5e-14 | 2.0e-15 | 3.5e-15 | 1.5e-14 | 1.7e-14 | 5.6e-16 | 126 |  |
| sigma geometriques, kappa = 1e+14 | 200x120 C | 7.6e-15 | 1.8e-14 | 1.9e-14 | 6.7e-16 | 1.1e-14 | 1.4e-14 | 1.6e-14 | 1.1e-15 | 100 |  |
| sigma multiples (5 x3, 2 x4) | 100x80 C | 3.4e-15 | 1.7e-14 | 1.8e-14 | 7.1e-16 | 5.0e-15 | 1.5e-14 | 1.5e-14 | 5.3e-16 | 103 | projecteurs : 2.2e-15 |
| rang 10 (120x100) | 120x100 C | 1.4e-15 | 1.7e-14 | 1.8e-14 | 7.4e-16 | 1.4e-15 | 1.0e-14 | 1.1e-14 | 8.9e-16 | 23 |  |
| rang 10, carree reelle | 100x100 R | 1.1e-15 | 9.2e-15 | 9.2e-15 | 7.4e-16 | 1.0e-15 | 1.0e-14 | 9.8e-15 | 1.2e-15 | 24 |  |
| matrice nulle | 50x30 R | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 0 |  |
| exemple section 3.1, delta = 1e-9 | 3x2 R | 2.2e-16 | 2.2e-16 | 3.2e-16 | 1.6e-16 | 1.6e-16 | 3.3e-16 | 1.4e-17 | 1.6e-16 | 1 |  |

## V2 – croissance avec la taille (figure `V2_croissance.png`)

| n | résidu | ‖U*U−I‖ | ‖V*V−I‖ | LAPACK résidu | LAPACK ‖U*U−I‖ | LAPACK ‖V*V−I‖ |
|---|---|---|---|---|---|---|
| 25 | 2.1e-15 | 7.4e-15 | 7.7e-15 | 2.3e-15 | 6.9e-15 | 6.8e-15 |
| 50 | 2.8e-15 | 1.6e-14 | 1.7e-14 | 2.0e-15 | 1.2e-14 | 1.2e-14 |
| 100 | 3.6e-15 | 2.4e-14 | 2.4e-14 | 2.3e-15 | 2.0e-14 | 2.0e-14 |
| 200 | 5.2e-15 | 5.5e-14 | 5.9e-14 | 2.6e-15 | 3.2e-14 | 3.2e-14 |
| 400 | 6.2e-15 | 8.6e-14 | 8.8e-14 | 3.0e-15 | 5.7e-14 | 5.7e-14 |
| 800 | 8.9e-15 | 1.8e-13 | 1.8e-13 | 3.6e-15 | 9.6e-14 | 9.7e-14 |

## V3 – SVD contre valeurs propres de A*A (figures `V3`, `V4`)

| κ | erreur relative σ_min, notre SVD | erreur relative σ_min, A*A |
|---|---|---|
| 1e+00 | 7.8e-16 | 1.6e-15 |
| 1e+01 | 9.7e-16 | 1.2e-15 |
| 1e+02 | 3.1e-15 | 1.1e-13 |
| 1e+03 | 6.5e-15 | 3.6e-11 |
| 1e+04 | 2.3e-14 | 3.0e-10 |
| 1e+05 | 5.1e-13 | 9.8e-08 |
| 1e+06 | 5.2e-13 | 7.8e-06 |
| 1e+07 | 1.5e-12 | 1.6e-04 |
| 1e+08 | 1.7e-10 | 2.5e-02 |
| 1e+09 | 9.1e-10 | 1.0e+00 |
| 1e+10 | 1.0e-07 | 1.0e+00 |
| 1e+11 | 1.9e-06 | 1.0e+00 |
| 1e+12 | 2.9e-06 | 1.0e+00 |
| 1e+13 | 6.1e-05 | 1.0e+00 |
| 1e+14 | 7.7e-05 | 1.0e+00 |
| 1e+15 | 1.0e+00 | 1.0e+00 |
| 1e+16 | 1.0e+00 | 1.0e+00 |

Exemple de la section 3.1 (δ = 1e-9) : notre SVD donne σ = 1.414213562373095, 1.000000e-09 ; A*A donne σ = 1.414213562373095, 0.000000e+00.
