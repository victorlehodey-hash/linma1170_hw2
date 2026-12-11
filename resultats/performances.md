# Performances (section 4)

Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = `numpy.linalg.svd` (gesdd, diviser pour régner) limité à 1 cœur (notre code est séquentiel). gesvd = `scipy.linalg.svd(..., lapack_driver='gesvd')`, qui utilise comme nous l'itération QR de Golub–Kahan : c'est la comparaison à algorithme égal.

Machine : Linux-6.18.58.1-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3, numpy 1.26.4.

| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) | notre / LAPACK | gesvd complète (s) | notre / gesvd | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.014 | 0.006 | 2.4 | 0.007 | 0.003 | 2.1 | 0.022 | 0.62 | 0.004 | 0.0000 | 0.004 | 0.006 | 1.71 |
| 200 | 0.108 | 0.036 | 3.0 | 0.039 | 0.015 | 2.8 | 0.173 | 0.63 | 0.030 | 0.0001 | 0.025 | 0.052 | 1.63 |
| 300 | 0.345 | 0.120 | 2.9 | 0.091 | 0.040 | 3.8 | 0.544 | 0.63 | 0.110 | 0.0001 | 0.074 | 0.160 | 1.60 |
| 400 | 0.805 | 0.287 | 2.8 | 0.220 | 0.090 | 3.7 | 1.321 | 0.61 | 0.243 | 0.0001 | 0.192 | 0.369 | 1.59 |
| 600 | 2.787 | 0.932 | 3.0 | 0.705 | 0.335 | 4.0 | 4.238 | 0.66 | 0.909 | 0.0002 | 0.641 | 1.234 | 1.56 |
| 800 | 6.796 | 2.216 | 3.1 | 1.590 | 0.726 | 4.3 | 10.409 | 0.65 | 2.317 | 0.0003 | 1.445 | 3.030 | 1.53 |
| 1000 | 13.299 | 4.385 | 3.0 | 2.970 | 1.272 | 4.5 | 19.186 | 0.69 | 4.442 | 0.0004 | 2.807 | 6.035 | 1.52 |

## Matrices réelles (chemin réel de svd)

| n | notre svd complète, A complexe (s) | notre svd complète, A réelle (s) | gain | LAPACK réelle (s) |
|---|---|---|---|---|
| 100 | 0.014 | 0.008 | 1.8 | 0.004 |
| 200 | 0.108 | 0.051 | 2.1 | 0.018 |
| 300 | 0.345 | 0.159 | 2.2 | 0.042 |
| 400 | 0.805 | 0.393 | 2.1 | 0.090 |
| 600 | 2.787 | 1.426 | 2.0 | 0.270 |
| 800 | 6.796 | 3.295 | 2.1 | 0.582 |
| 1000 | 13.299 | 6.820 | 1.9 | 1.276 |

Pente log-log (4 plus grandes tailles) : SVD complète 3.07, valeurs seules 2.97.

Coût en m à n = 200 (P4) : m = 200 : 0.111 s, m = 400 : 0.210 s, m = 800 : 0.352 s, m = 1600 : 0.656 s, m = 3200 : 1.267 s
