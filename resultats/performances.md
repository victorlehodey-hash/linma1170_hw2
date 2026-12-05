# Performances (section 4)

Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = `numpy.linalg.svd` limité à 1 cœur (notre code est séquentiel).

Machine : Linux-6.18.58.1-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3, numpy 1.26.4.

| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) | notre / LAPACK | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.015 | 0.006 | 2.4 | 0.007 | 0.004 | 2.0 | 0.004 | 0.0000 | 0.004 | 0.006 | 1.71 |
| 200 | 0.105 | 0.037 | 2.9 | 0.036 | 0.015 | 3.0 | 0.031 | 0.0001 | 0.024 | 0.056 | 1.63 |
| 300 | 0.347 | 0.117 | 3.0 | 0.108 | 0.044 | 3.2 | 0.118 | 0.0001 | 0.078 | 0.206 | 1.60 |
| 400 | 0.882 | 0.282 | 3.1 | 0.223 | 0.091 | 4.0 | 0.320 | 0.0001 | 0.185 | 0.377 | 1.59 |
| 600 | 2.912 | 1.008 | 2.9 | 0.732 | 0.309 | 4.0 | 0.919 | 0.0002 | 0.659 | 1.363 | 1.56 |
| 800 | 6.951 | 2.341 | 3.0 | 1.626 | 0.792 | 4.3 | 2.336 | 0.0003 | 1.646 | 3.342 | 1.53 |
| 1000 | 13.709 | 4.804 | 2.9 | 3.155 | 1.365 | 4.3 | 4.834 | 0.0004 | 2.994 | 6.174 | 1.52 |

Pente log-log (4 plus grandes tailles) : SVD complète 2.99, valeurs seules 3.08.

Coût en m à n = 200 (P4) : m = 200 : 0.110 s, m = 400 : 0.213 s, m = 800 : 0.395 s, m = 1600 : 0.659 s, m = 3200 : 1.224 s
