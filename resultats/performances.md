# Performances (section 4)

Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = `numpy.linalg.svd` limité à 1 cœur (notre code est séquentiel).

Machine : Linux-6.18.58.1-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3, numpy 1.26.4.

| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) | notre / LAPACK | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.018 | 0.007 | 2.6 | 0.009 | 0.003 | 2.0 | 0.005 | 0.0002 | 0.005 | 0.007 | 1.71 |
| 200 | 0.110 | 0.035 | 3.1 | 0.038 | 0.016 | 2.9 | 0.034 | 0.0001 | 0.026 | 0.049 | 1.63 |
| 300 | 0.337 | 0.131 | 2.6 | 0.100 | 0.048 | 3.4 | 0.106 | 0.0001 | 0.076 | 0.154 | 1.60 |
| 400 | 0.875 | 0.273 | 3.2 | 0.204 | 0.091 | 4.3 | 0.331 | 0.0001 | 0.168 | 0.374 | 1.59 |
| 600 | 2.962 | 1.009 | 2.9 | 0.707 | 0.293 | 4.2 | 0.925 | 0.0002 | 0.634 | 1.402 | 1.56 |
| 800 | 7.129 | 2.361 | 3.0 | 1.769 | 0.771 | 4.0 | 2.260 | 0.0004 | 1.552 | 3.313 | 1.53 |
| 1000 | 15.322 | 5.059 | 3.0 | 3.287 | 1.370 | 4.7 | 5.287 | 0.0005 | 3.729 | 6.288 | 1.52 |

Pente log-log (4 plus grandes tailles) : SVD complète 3.11, valeurs seules 3.16.

Coût en m à n = 200 (P4) : m = 200 : 0.101 s, m = 400 : 0.187 s, m = 800 : 0.351 s, m = 1600 : 0.672 s, m = 3200 : 1.273 s
