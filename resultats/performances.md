# Performances (section 4)

Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = `numpy.linalg.svd` (gesdd, diviser pour régner) limité à 1 cœur (notre code est séquentiel). gesvd = `scipy.linalg.svd(..., lapack_driver='gesvd')`, qui utilise comme nous l'itération QR de Golub–Kahan : c'est la comparaison à algorithme égal.

Machine : Linux-6.18.44-fc-v1478-x86_64-with-glibc2.39, Python 3.13.18, numpy 2.5.3.

| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) | notre / LAPACK | gesvd complète (s) | notre / gesvd | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.005 | 0.002 | 2.4 | 0.003 | 0.001 | 1.7 | 0.009 | 0.58 | 0.001 | 0.0000 | 0.001 | 0.002 | 1.71 |
| 200 | 0.036 | 0.012 | 2.9 | 0.015 | 0.008 | 2.4 | 0.056 | 0.64 | 0.010 | 0.0000 | 0.008 | 0.016 | 1.63 |
| 300 | 0.125 | 0.041 | 3.0 | 0.040 | 0.018 | 3.1 | 0.215 | 0.58 | 0.038 | 0.0000 | 0.027 | 0.060 | 1.60 |
| 400 | 0.279 | 0.091 | 3.1 | 0.091 | 0.040 | 3.1 | 0.513 | 0.54 | 0.085 | 0.0000 | 0.064 | 0.129 | 1.59 |
| 600 | 1.091 | 0.362 | 3.0 | 0.304 | 0.155 | 3.6 | 1.671 | 0.65 | 0.322 | 0.0001 | 0.287 | 0.478 | 1.56 |
| 800 | 2.671 | 0.832 | 3.2 | 0.724 | 0.374 | 3.7 | 5.372 | 0.50 | 0.737 | 0.0001 | 0.704 | 1.224 | 1.53 |
| 1000 | 5.818 | 1.558 | 3.7 | 1.331 | 0.714 | 4.4 | 12.741 | 0.46 | 1.746 | 0.0002 | 1.571 | 2.495 | 1.52 |

## Matrices réelles (chemin réel de svd)

| n | notre svd complète, A complexe (s) | notre svd complète, A réelle (s) | gain | LAPACK réelle (s) |
|---|---|---|---|---|
| 100 | 0.005 | 0.003 | 2.0 | 0.002 |
| 200 | 0.036 | 0.017 | 2.1 | 0.007 |
| 300 | 0.125 | 0.053 | 2.4 | 0.019 |
| 400 | 0.279 | 0.129 | 2.2 | 0.040 |
| 600 | 1.091 | 0.506 | 2.2 | 0.122 |
| 800 | 2.671 | 1.282 | 2.1 | 0.293 |
| 1000 | 5.818 | 2.654 | 2.2 | 0.537 |

Pente log-log (4 plus grandes tailles) : SVD complète 3.30, valeurs seules 3.10.

Coût en m à n = 200 (P4) : m = 200 : 0.034 s, m = 400 : 0.063 s, m = 800 : 0.131 s, m = 1600 : 0.255 s, m = 3200 : 0.481 s
