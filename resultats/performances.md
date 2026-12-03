# Performances (section 4)

Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = `numpy.linalg.svd` limité à 1 cœur (notre code est séquentiel).

Machine : Linux-6.18.44-fc-v1157-x86_64-with-glibc2.39, Python 3.13.18, numpy 2.5.3.

| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) | notre / LAPACK | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.005 | 0.002 | 2.4 | 0.003 | 0.001 | 1.8 | 0.001 | 0.0000 | 0.001 | 0.002 | 1.69 |
| 200 | 0.033 | 0.012 | 2.8 | 0.013 | 0.006 | 2.5 | 0.010 | 0.0000 | 0.008 | 0.015 | 1.65 |
| 300 | 0.107 | 0.037 | 2.9 | 0.041 | 0.021 | 2.6 | 0.032 | 0.0000 | 0.023 | 0.053 | 1.61 |
| 400 | 0.246 | 0.079 | 3.1 | 0.076 | 0.034 | 3.2 | 0.084 | 0.0000 | 0.052 | 0.108 | 1.59 |
| 600 | 0.974 | 0.337 | 2.9 | 0.249 | 0.160 | 3.9 | 0.387 | 0.0000 | 0.284 | 0.437 | 1.55 |
| 800 | 2.444 | 0.806 | 3.0 | 0.689 | 0.372 | 3.5 | 0.745 | 0.0001 | 0.590 | 1.104 | 1.54 |
| 1000 | 5.007 | 1.550 | 3.2 | 1.263 | 0.772 | 4.0 | 1.547 | 0.0001 | 1.562 | 2.617 | 1.52 |

Pente log-log (4 plus grandes tailles) : SVD complète 3.29, valeurs seules 3.25.

Coût en m à n = 200 (P4) : m = 200 : 0.031 s, m = 400 : 0.054 s, m = 800 : 0.114 s, m = 1600 : 0.214 s, m = 3200 : 0.471 s
