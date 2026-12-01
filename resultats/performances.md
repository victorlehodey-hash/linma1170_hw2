# Performances (section 4)

Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = `numpy.linalg.svd` limité à 1 cœur (notre code est séquentiel).

Machine : Linux-6.18.44-fc-v1045-x86_64-with-glibc2.39, Python 3.13.18, numpy 2.5.3.

| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) | notre / LAPACK | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 0.008 | 0.003 | 2.5 | 0.004 | 0.002 | 2.0 | 0.003 | 0.0000 | 0.002 | 0.004 | 1.69 |
| 200 | 0.071 | 0.020 | 3.6 | 0.017 | 0.008 | 4.3 | 0.021 | 0.0000 | 0.011 | 0.040 | 1.65 |
| 300 | 0.159 | 0.054 | 3.0 | 0.038 | 0.017 | 4.2 | 0.049 | 0.0000 | 0.028 | 0.081 | 1.61 |
| 400 | 0.330 | 0.115 | 2.9 | 0.080 | 0.038 | 4.1 | 0.106 | 0.0000 | 0.059 | 0.164 | 1.59 |
| 600 | 1.176 | 0.394 | 3.0 | 0.276 | 0.139 | 4.3 | 0.372 | 0.0000 | 0.239 | 0.564 | 1.55 |
| 800 | 3.105 | 0.955 | 3.3 | 0.659 | 0.332 | 4.7 | 1.012 | 0.0001 | 0.677 | 1.554 | 1.54 |
| 1000 | 5.768 | 1.712 | 3.4 | 1.188 | 0.627 | 4.9 | 2.152 | 0.0001 | 1.591 | 2.846 | 1.52 |

Pente log-log (4 plus grandes tailles) : SVD complète 3.15, valeurs seules 2.97.

Coût en m à n = 200 (P4) : m = 200 : 0.038 s, m = 400 : 0.077 s, m = 800 : 0.164 s, m = 1600 : 0.317 s, m = 3200 : 0.600 s
