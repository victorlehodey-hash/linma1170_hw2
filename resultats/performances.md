# Performances (section 4)

Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = `numpy.linalg.svd` limité à 1 cœur (notre code est séquentiel).

Machine : Linux-6.18.58.1-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3, numpy 1.26.4.

| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) | notre / LAPACK | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.017 | 0.007 | 2.4 | 0.006 | 0.003 | 2.8 | 0.006 | 0.0000 | 0.003 | 0.008 | 1.71 |
| 200 | 0.136 | 0.055 | 2.5 | 0.033 | 0.015 | 4.2 | 0.044 | 0.0001 | 0.023 | 0.071 | 1.63 |
| 300 | 0.447 | 0.158 | 2.8 | 0.093 | 0.040 | 4.8 | 0.154 | 0.0001 | 0.108 | 0.221 | 1.60 |
| 400 | 1.069 | 0.369 | 2.9 | 0.215 | 0.084 | 5.0 | 0.433 | 0.0001 | 0.181 | 0.536 | 1.59 |
| 600 | 4.133 | 1.438 | 2.9 | 0.645 | 0.328 | 6.4 | 1.385 | 0.0003 | 0.677 | 2.069 | 1.56 |
| 800 | 9.319 | 3.315 | 2.8 | 1.510 | 0.674 | 6.2 | 3.704 | 0.0003 | 1.821 | 5.534 | 1.53 |
| 1000 | 17.887 | 6.281 | 2.8 | 2.923 | 1.358 | 6.1 | 6.472 | 0.0004 | 3.032 | 8.739 | 1.52 |

Pente log-log (4 plus grandes tailles) : SVD complète 3.07, valeurs seules 3.09.

Coût en m à n = 200 (P4) : m = 200 : 0.127 s, m = 400 : 0.325 s, m = 800 : 0.497 s, m = 1600 : 0.979 s, m = 3200 : 1.803 s
