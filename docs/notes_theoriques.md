# LINMA1170 – Devoir 2 : notes théoriques

Ces notes justifient chaque choix du code, avec sa source, et interprètent les résultats.
Elles servent de base aux transparents et à la préparation des questions de l'oral.
Les chiffres viennent de `resultats/validation.md`, `resultats/performances.md` et
`resultats/application.md` (mêmes exécutions que les figures).

## 0. Vue d'ensemble

Algorithme de Golub–Kahan–Reinsch (énoncé §3.2), pour m ≥ n :

```
A ──(1) Householder──▶ Q_B^* A P_B = B          bidiagonale complexe     src/1householder.c
B ──(2) phases──────▶ D_L^* B D_R = B̃            bidiagonale réelle ≥ 0   src/2bidiagReelle.c
B̃ ──(3) QR implicite─▶ U_B^T B̃ V_B = Σ           rotations de Givens      src/3qrBidiagonale.c
(4) signes, tri, U = Q_B D_L U_B, V = P_B D_R V_B                       src/4svd.c
```

Si A est réelle, les étapes 1 et 4 utilisent `src/1householderReel.c` (même algorithme en `double`, §5) ;
à l'étape 2, les phases π_k et χ_k valent alors ±1.

**Contrôle des entrées** (`svd`, en une seule passe sur A) : dimensions et `ld` invalides, ou un
coefficient NaN ou infini, donnent le code −1 plutôt que des NaN en sortie. La même passe détecte si
toutes les parties imaginaires sont nulles (chemin réel). La variable globale `svdCheminReel = 0`
force le chemin complexe : c'est ce qui permet de mesurer le gain du chemin réel à matrice égale.
Cette passe coûte O(mn), négligeable devant le O(mn²) du reste.

Si m < n, on traite A^* = V Σ U^* (de taille n × m, avec n > m). Dans le code, il suffit d'échanger les
pointeurs de sortie (U, ldu) ↔ (V, ldv) : aucune copie supplémentaire, puisque A est de toute façon
recopiée (elle est `const`).

| Brique | Source |
|---|---|
| Réflecteur, choix du signe, HB = B − 2v(v^T B)/(v^T v), H jamais formé | CM « Eigenvalues », slides 49–53 ; APE QR |
| Réduction à deux côtés (Hessenberg/tridiagonale) | CM slides 54–55 |
| Réflecteur complexe, réflecteur à droite sur r̄ | énoncé, étape 1 |
| Rotations de Givens, `hypot`, c = 1 et s = 0 si r = 0 | APE QR §2 |
| QR avec décalage, déflation, plafond de pas | CM slides 47–48 et 56–57 ; APE-7 |
| Décalage de Wilkinson, cas d_k = 0, déflation absolue | énoncé, étape 3 |
| Mesures ‖A − QR‖/‖A‖, ‖Q^*Q − I‖, matrice nulle en absolu | APE QR, question 3 |
| Ne pas former A^*A | énoncé §3.1 ; CM slides 15–19 (même idée : ne pas transformer un problème bien conditionné en problème mal conditionné) |
| Interface Python par ctypes | TP_CSR/interface.py |

Pas de BLAS : aucun TP ni CM ne l'utilise, toutes les boucles sont écrites à la main comme en APE 1 et APE QR.

## 1. Étape 1 – bidiagonalisation de Householder complexe

**Réflecteur.** Soit x ∈ C^ℓ, x_1 = e^{iθ}|x_1| (θ = 0 si x_1 = 0), α = −e^{iθ}‖x‖ et w = x − αe_1. Alors
H = I − 2ww^*/(w^*w) vérifie Hx = αe_1 (énoncé). Deux remarques sont exploitées dans le code :

* **Pas d'annulation** : w_1 = x_1 − α = e^{iθ}(|x_1| + ‖x‖), somme de deux nombres positifs.
  C'est la version complexe du choix « s = signe(x_1) » du CM (slide 53).
* **w^*w sans boucle** : w^*w = (|x_1| + ‖x‖)² + (‖x‖² − |x_1|²) = 2‖x‖(‖x‖ + |x_1|).
  On normalise ensuite w par w_1, comme LAPACK : v = w/w_1, v_1 = 1, et
  β = 2|w_1|²/(w^*w) = 1 + |x_1|/‖x‖, toujours compris entre 1 et 2 (aucun débordement possible de β).
* **Norme avec mise à l'échelle** : ‖x‖ = s·‖x/s‖ avec s = max_i(|Re x_i|, |Im x_i|), comme `dznrm2`
  (BLAS). Sans cela, la somme des carrés déborde pour des coefficients ≈ 10²⁰⁰ ou s'annule pour
  ≈ 10⁻²⁰⁰ (testé dans `test_etapes` : σ(cA) = c σ(A) pour c = 10^±200).
* **Rangement** : la queue de v remplace celle de x, dans la zone de W que le réflecteur annule.
  On ne range à part que v_1 = 1 (`w1G[k]`) et β (`betaG[k]`), comme LAPACK.
* Si la queue de x est nulle, x est déjà de la forme voulue : on prend H = I (β = 0) et on garde
  d_k = x_1 complexe. L'étape 2 absorbe sa phase. C'est le cas du dernier réflecteur H_n quand m = n.

**Réflecteur à droite.** Pour annuler une partie de ligne r^T, on construit G pour r̄ : G étant
hermitienne, r^T G = (G r̄)^* = ᾱ e_1^T. Dans le code, on conjugue la ligne en place, on construit le
réflecteur, puis on écrit e_k = ᾱ.

**Application sans former H** : HX = X − w (β w^*X), soit un produit scalaire puis une mise à jour par
colonne, avec l'indice de ligne le plus interne (stockage par colonnes ; cf. APE QR, ordre des
boucles). À droite, YG = Y − β (Yv) v^* : on calcule t = Yv colonne par colonne, puis on met à jour.

**Efficacité** (mesurée, voir §8) :
* les boucles internes calculent parties réelle et imaginaire à la main (un `double complex` est un
  tableau de deux `double`, norme C99 §6.2.5). Le produit complexe C99 contient des tests NaN/inf qui
  empêchent le compilateur de vectoriser ;
* la seconde passe de G_k (Y ← Y − β t v^*) et le réflecteur à gauche H_{k+1} sont appliqués dans la
  **même passe**, colonne par colonne : dès que la colonne k+1 est à jour, H_{k+1} est construit, puis
  appliqué à chaque colonne suivante juste après sa mise à jour. La sous-matrice restante est parcourue
  2 fois par pas au lieu de 3 (moins de trafic mémoire, mêmes opérations).

**Coût** (m = n, en multiplications-additions complexes, une MAC complexe valant 8 flops) :
Σ_k 2(n−k)² ≈ 2n³/3 par côté, soit **4n³/3 MAC ≈ 10,7 n³ flops**.

## 2. Étape 2 – bidiagonale réelle

χ_1 = 1, π_k = d_k χ_k / |d_k|, χ_{k+1} = π_k ē_k / |e_k| (π_k = χ_k si d_k = 0, χ_{k+1} = 1 si e_k = 0).

* π̄_k d_k χ_k = (d̄_k χ̄_k / |d_k|) d_k χ_k = |d_k| |χ_k|² = |d_k| ;
* π̄_k e_k χ_{k+1} = π̄_k e_k π_k ē_k / |e_k| = |π_k|² |e_k|² / |e_k| = |e_k|.

Comme B = D_L B̃ D_R^*, on obtient A = (Q_B D_L) B̃ (P_B D_R)^*. Coût en O(n), négligeable (0,2 ms pour n = 1000, contre 1,7 s pour la bidiagonalisation).

**Conséquence pratique** : toutes les rotations de l'étape 3 sont réelles. On accumule donc U_B et V_B en
`double` (n × n) et non en `double complex`. Les rotations étant réelles (c, s ∈ R), les appliquer à des
tableaux complexes coûterait 2 fois plus d'opérations et de mémoire, pas 4 : le facteur 4 ne vaudrait
que pour des rotations complexes. Face à LAPACK (§8), `zgesvd` applique ces rotations à Q_B et P_B^*
complexes (m × n et n × n) au lieu de U_B et V_B réelles (n × n) : 2 fois plus d'opérations pour
m = n, davantage si m > n.

## 3. Étape 3 – QR implicite de Golub–Kahan

**Pourquoi ça marche.** Les σ_k² sont les valeurs propres de T = B̃^T B̃, qui est tridiagonale
symétrique. Un pas QR décalé sur T (CM slide 57) a pour première rotation celle qui annule le second
coefficient de la première colonne de T − µI, soit (d_p² − µ, d_p e_p, 0, …). C'est exactement
y = d_p² − µ, z = d_p e_p. Les rotations suivantes ne servent qu'à rétablir la forme bidiagonale
(chasse du coefficient parasite) sans toucher à la première colonne. Par le théorème du Q implicite,
on a donc effectué un pas QR sur T **sans jamais la former**, ce qui préserve la précision (§3.1).
Un pas coûte O(q − p) sans vecteurs.

**Conventions.** J = [c −s; s c], (y z)J = (r 0) ; rotation à droite : B̃ ← B̃ J_{k,k+1}, V_B ← V_B J ;
à gauche : B̃ ← J^T B̃, U_B ← U_B J. Le même `tournerColonnes` sert pour U_B et V_B. Le cas r = 0
donne J = I (APE QR).

**Décalage de Wilkinson.** Valeur propre de [a b; b c] la plus proche de c, avec δ = (a − c)/2 :
µ = c − b²/(δ + sign(δ)√(δ² + b²)). Cette formule est obtenue en multipliant par la quantité conjuguée :
pas de soustraction de nombres voisins, même argument que le signe du réflecteur. Pourquoi pas le
décalage de Rayleigh µ = c ? APE-7 (exercice 3B) montre qu'il stagne sur [2 1; 1 2] (symétrie parfaite),
alors que le décalage de Wilkinson garantit la convergence pour une tridiagonale symétrique.

**Déflation** : |e_k| ≤ τ‖B‖ ou |d_k| ≤ τ‖B‖ ⇒ coefficient mis à 0, avec τ = 10ε et ‖B‖ = max(|d_k| + |e_k|)
calculé une fois (comme η en APE-7). Par Weyl, chaque modification déplace les σ d'au plus τ‖B‖ :
c'est du même ordre que l'erreur inévitable de la bidiagonalisation. Un test relatif
|e_k| ≤ ε(|d_k| + |d_{k+1}|) coûterait des pas inutiles, car e_k stagne au niveau ε‖B‖.

**Mise à l'échelle** : on divise d et e par ‖B‖ avant l'itération et on remultiplie à la fin. Les carrés
d_k², e_k² du décalage et du premier pas ne débordent plus ; les rotations ne dépendent pas de l'échelle.

**Cas d_k = 0** (indispensable pour les matrices de rang déficient, testé dans `test_etapes`) :
* si k < q, des rotations à gauche sur les lignes (j, k), j = k+1..q, chassent e_k le long de la ligne k ;
* si k = q, des rotations à droite sur les colonnes (j, q), j = q−1..p, chassent e_{q−1} vers le haut.

Le bloc est alors scindé. Sur une bidiagonale dont tous les e_k sont non nuls, d_k = 0 n'entraîne qu'une
seule valeur singulière nulle (rang ≥ n − 1). Le test « d_0 = d_5 = d_6 = d_q = 0 » le montre : un seul
passage est nécessaire.

**Nombre de pas** : environ 1,5 à 1,7 pas de Golub–Kahan par valeur singulière, décroissant avec n
(figure P3). Pour une tridiagonale symétrique, la convergence avec décalage de Wilkinson est en
pratique cubique : quelques pas isolent e_{q−1}. De plus, pendant ces pas, les autres e_k décroissent
aussi, si bien que les blocs suivants démarrent déjà « préconvergés ». Plafond retenu : 30·min(m, n) pas
au total (`PAS_MAX_PAR_VALEUR`), soit 30 par valeur singulière en moyenne (code de retour 1),
20 fois la valeur observée. Mesure (P3) : 1,71 pas par σ à n = 100, 1,52 à n = 1000.

## 4. Étape 4 – signes, tri, assemblage

* σ_k = |d_k| ; si d_k < 0, on change le signe de la colonne k de V_B (car B̃ = U_B diag(d) V_B^T).
* Tri par sélection : au plus n − 1 échanges. On permute les colonnes **réelles** de U_B et V_B (n × n)
  plutôt que celles, complexes, de U (m × n).
* U = H_1(H_2(⋯ H_n [D_L U_B; 0])) : on écrit [D_L U_B; 0] directement dans le tableau U de
  l'utilisateur, puis on applique les réflecteurs **du dernier au premier**, H_k n'agissant que sur les
  lignes k..m. Même principe pour V = G_1(⋯ G_{n−2} D_R V_B). C'est la question 5 du thème « Algorithme
  QR » de la liste d'examen : on n'a jamais besoin de former Q_B.
* **Par blocs de 8 réflecteurs** (`TAILLE_BLOC`) : au lieu de parcourir tout U pour chaque réflecteur,
  on applique H_k, …, H_{k−7} à une colonne de U pendant qu'elle est dans le cache, puis on passe à la
  colonne suivante. Chaque coefficient subit exactement les mêmes opérations, dans le même ordre, mais
  U est lue 8 fois moins souvent en mémoire.
* Coût : Σ_k 2(m−k)n + Σ_k 2(n−k)n ≈ **2n³ MAC complexes ≈ 16n³ flops** (m = n).

## 5. Optimisations retenues et écartées

Retenues (les points 1 à 13 s'appuient sur le cours) :
1. Réflecteurs et rotations jamais formés.
2. A^*A jamais formé.
3. U = NULL ou V = NULL : U_B ou V_B ne sont pas alloués, aucune rotation n'est accumulée de ce côté et
   l'assemblage est sauté. Les valeurs seules (U = V = NULL) coûtent alors l'étape 1 + O(n²) :
   ×2,4 (n = 100) à ×3,7 (n = 1000) plus rapides que la SVD complète. Ce rapport est celui de
   U = V = NULL ; V = NULL seul n'économise que V_B et l'application de P_B.
4. Accumulation réelle après l'étape 2.
5. Tri sur U_B et V_B réels.
6. Une seule copie de travail W, avec les réflecteurs rangés dans les zones annulées.
7. Toutes les allocations faites une fois, en tête de `svd`.
8. Accès mémoire par colonnes contiguës.
9. Arithmétique complexe écrite sur parties réelle et imaginaire dans les boucles internes (§1).
10. Bidiagonalisation : seconde passe de G_k et H_{k+1} fusionnées (§1).
11. Assemblage de U et V par blocs de 8 réflecteurs par colonne (§4).
12. **QR préalable si m ≫ n** (variante facultative de l'énoncé) : A = QR, SVD de R (n × n), U = Q[U_R; 0].
    Valeurs seules : 4mn² − 4n³/3 flops directement, contre 2mn² + 2n³ avec QR, d'où un gain dès
    m > 5n/3 en théorie. Avec U, il faut en plus appliquer Q (O(mn²)). Seuils mesurés : m ≥ 2n
    pour les valeurs seules (gain ×1,3 à m = 4n, ×1,8 à m = 20n), m ≥ 3n avec U.
13. Mise à l'échelle de ‖x‖ (§1) et de B (§3) : robustesse, coût négligeable.
14. Option `make NATIVE=1` (`-march=native`, vectorisation AVX) : ≈ ×1,5–1,9 de plus, mais l'exécutable
    ne tourne que sur un processeur compatible, d'où une option et non le réglage par défaut.
15. **Chemin réel** : si toutes les parties imaginaires de A sont nulles, les étapes 1 et 4 se font en
    `double` (`src/1householderReel.c`). Une multiplication-addition complexe coûte 4 multiplications et
    4 additions réelles, et un complexe occupe deux fois plus de mémoire. Gain mesuré sur la SVD complète :
    ×2,0 à ×2,4 selon n (×2,2 à n = 1000) ; bidiagonalisation ≈ ×2, assemblage ≈ ×1,7. L'accumulation des rotations (étape 3), réelle dans les deux cas,
    ne change pas et devient la plus grande part du temps. Les matrices de l'application sont réelles.

Effet des points 9 à 11 (n = 1000, meilleur de 3, même machine et même compilateur pour chaque
comparaison avec/sans ; mesures séparées du tableau de `performances.md`, dont les temps absolus
diffèrent : seuls les **rapports** sont à retenir) : avec gcc 13, la
SVD complète prend 4,6 s avec ces optimisations et 5,7 s sans (×1,2), les valeurs seules 1,4 s contre
1,8 s (×1,25), et 3,2 s / 0,9 s avec `NATIVE=1`. Avec gcc 11, qui vectorise mal le produit complexe C99,
l'écart est bien plus grand : 4,9 s contre 12,8 s (×2,6) et 1,35 s contre 5,3 s (×3,9).

Essayé et écarté : accumuler les rotations de l'étape 3 et les appliquer à U_B, V_B par paquets de
lignes (meilleure réutilisation du cache) : aucun gain mesuré, U_B et V_B (2 × 8 Mo à n = 1000) tenant
déjà dans le cache L3.

Écartées (hors cours ou peu rentables), à citer comme pistes :
* Householder par blocs (forme WY, opérations de niveau 3) : c'est ce qui rend LAPACK rapide.
* Divide-and-conquer (`zgesdd`).
* Variante de Demmel–Kahan.
* Méthode de Jacobi.

## 6. Validation (section 4) – interprétation

Voir `resultats/validation.md` et les figures V2–V4. Couverture : 13 familles de matrices (16 cas du
tableau V1 : aléatoires réelles et complexes, m > n, m < n, m ≫ n, m ≪ n, une ligne, une colonne,
σ géométriques jusqu'à κ = 10¹⁴, σ multiples, rang déficient, matrice nulle, exemple §3.1), plus
51 tests unitaires des étapes (`make test`, tous passent).

* **Ordre de grandeur ε.** L'algorithme n'utilise que des transformations unitaires (réflecteurs,
  rotations, phases), qui sont stables au sens inverse. Les (U, Σ, V) calculés sont la SVD exacte
  d'une matrice A + E, avec ‖E‖ ≤ p(m, n) ε ‖A‖. Résidu et orthogonalité sont donc des petits multiples
  de ε, et par Weyl |σ̂_k − σ_k| ≤ ‖E‖_2 ≈ p(n) ε σ_1.
* **Croissance avec n** (V2). Chaque coefficient subit O(n) réflecteurs et O(n) rotations, chacun
  ajoutant une erreur relative d'ordre ε. Les erreurs d'arrondi se compensant en partie, on observe :
  * un résidu relatif qui croît comme ≈ ε√n (de 1,8e-15 à 8,5e-15 entre n = 25 et 800) ;
  * ‖U^*U − I‖_F qui croît comme ≈ εn (de 5,7e-15 à 1,6e-13). Ce n'est pas une dégradation par
    coefficient : chacun des n² produits scalaires u_j^*u_k a une erreur d'ordre ε, et une norme de
    Frobenius de n² termes d'ordre ε vaut ≈ nε (à n = 800, 1,6e-13 ≈ 0,9·800ε).

  LAPACK fait environ 1,7 fois mieux sur l'orthogonalité : il calcule les vecteurs par divide-and-conquer,
  avec moins de rotations accumulées.
* **Vecteurs singuliers non comparés coefficient par coefficient** : ils ne sont définis qu'à une phase
  près (u_k, v_k) → (e^{iθ}u_k, e^{iθ}v_k), ou à un sous-espace près pour une σ multiple. Pour les σ
  multiples, on compare donc les projecteurs U_I U_I^* aux projecteurs exacts : écart 2,3e-15.
* **Rang déficient et matrice nulle** : σ ≈ ε σ_1 (ou 0) là où l'on attend 0 ; résidu absolu pour A = 0.
* **κ jusqu'à 10¹⁴** : l'erreur max |Δσ|/σ_1 reste ≈ 10⁻¹⁵. En revanche, l'erreur **relative** sur
  σ_min croît comme ε κ (V3, pointillés). C'est la limite de toute méthode stable au sens inverse :
  les petites σ n'ont qu'une précision absolue. À κ = 10¹⁵, σ_min = 10⁻¹⁵ < τ‖B‖ ≈ 2·10⁻¹⁵ est mise à 0
  par la déflation, ce qui est cohérent avec cette précision absolue.

## 7. Pourquoi ne pas passer par A^*A (énoncé §3.1, figures V3 et V4)

Former A^*A introduit une erreur d'ordre ε‖A‖², d'où une erreur ε σ_1²/σ_k sur σ_k, soit une erreur
relative ε κ² sur σ_min (au lieu de ε κ).

* V3 : la courbe A^*A suit ε κ² et perd tout (erreur relative 1) dès κ ≈ 1/√ε ≈ 7·10⁷. À κ = 10⁸, elle
  est déjà à 2,5·10⁻², contre 1,7·10⁻¹⁰ pour notre SVD.
* V4 (κ = 10¹⁴) : nos erreurs absolues restent sous ε σ_1 pour tous les σ_k, alors que celles de A^*A
  suivent ε σ_1²/σ_k. Sous σ = √ε σ_1 ≈ 10⁻⁸, A^*A ne renvoie plus que du bruit d'ordre 10⁻⁸.
* Exemple de l'énoncé (δ = 10⁻⁹) : notre SVD donne σ_2 = 1,000000·10⁻⁹ ; A^*A donne σ_2 = 0.

## 8. Performances (figures P1–P4)

* **O(n³)** : pente log-log de 3,3 pour la SVD complète (3,1 pour les valeurs seules) (P1) ; à n fixé, coût linéaire en m (P4),
  conformément au O(mn²) attendu.
* **Valeurs seules ou SVD complète** : prédiction (10,7 + 16 + ≈ 9)/10,7 ≈ 3,3, mesure 3,0–3,7 à n = 600–1000.
  Les ≈ 9n³ flops réels du QR avec vecteurs correspondent à ≈ 1,5n pas × n/2 rotations par pas × 2
  matrices × 6n flops.
* **Partie la plus coûteuse** (P2) : l'assemblage de U et V (43–46 % pour n ≥ 600), puis la
  bidiagonalisation (≈ 30 %), puis l'accumulation des rotations (≈ 27 %). Sans vecteurs, la bidiagonalisation
  représente 97 % du temps.
* **Comparaison à LAPACK, à algorithme comparable** (1 cœur) : `zgesvd` suit le même schéma que nous
  (bidiagonalisation de Householder, puis itération QR implicite sur la bidiagonale), avec deux
  différences : sa bidiagonalisation est par blocs (`zgebrd`), et son QR (`zbdsqr`) ajoute des pas sans
  décalage de Demmel–Kahan et des critères de convergence relatifs. Dire « le même type
  d'algorithme », pas « exactement le même ». Nous sommes 1,5 à 2,2 fois plus rapides que lui (5,8 s contre 12,7 s à
  n = 1000). Raison principale : nous accumulons les rotations dans U_B et V_B réels (n × n), puis
  appliquons Q_B et P_B une seule fois, alors que `zgesvd` forme Q_B et P_B puis applique chaque rotation
  (réelle) à des vecteurs complexes de longueur m pour U, au lieu de vecteurs réels de longueur n.
* **Comparaison à `numpy.linalg.svd`** (`zgesdd`, 1 cœur) : nous sommes 3,6 à 4,4 fois plus lents pour
  n ≥ 600 (≈ 2,5 fois avec `NATIVE=1`). Deux différences d'algorithme l'expliquent : `zgesdd` calcule les
  vecteurs de la bidiagonale par divide-and-conquer (bien moins d'opérations que l'accumulation de
  ≈ 1,5n pas de rotations), et regroupe les réflecteurs par blocs (forme WY) pour faire des produits
  matrice–matrice qui réutilisent le cache. Nos opérations sont de niveau 2 (une colonne à la fois),
  limitées par la bande passante mémoire.
* **Matrices réelles** (chemin réel) : ≈ 2,2 fois plus rapide qu'en complexe sur la SVD complète
  (2,7 s contre 5,8 s à n = 1000) ; `dgesdd` prend 0,54 s.

## 9. Questions probables à l'oral (réponses courtes)

1. **Pourquoi Householder plutôt que Gram–Schmidt pour la bidiagonalisation ?** Orthogonalité à ε près
   indépendamment du conditionnement. Gram–Schmidt classique perd l'orthogonalité en ε κ², la version
   modifiée en ε κ (APE QR).
2. **Pourquoi deux réflecteurs différents à gauche et à droite ?** Un seul réflecteur appliqué des deux
   côtés (similitude) ne donnerait qu'une forme de Hessenberg. Ici, on veut des transformations
   *équivalentes* (U ≠ V), donc indépendantes à gauche et à droite : on peut annuler plus (bidiagonale).
3. **Que se passe-t-il si on n'utilise pas de décalage ?** Convergence linéaire au rapport
   (σ_{k+1}/σ_k)², qui peut être arbitrairement lente (APE-7). Avec Wilkinson : ≈ 1,5 pas par σ.
4. **Pourquoi « implicite » ?** On ne forme ni T = B^T B ni T − µI. Le théorème du Q implicite garantit
   que la première rotation, suivie de la chasse du coefficient parasite, reproduit le pas QR explicite.
   Le coût est O(n) par pas au lieu de O(n³).
5. **Lien σ / valeurs propres** : A^*A v_k = σ_k² v_k, AA^* u_k = σ_k² u_k ; la matrice hermitienne
   augmentée [0 A; A^* 0] a pour valeurs propres ±σ_k (et |m − n| fois zéro). Pour A normale, σ_k = |λ_k|.
6. **Conditionnement des σ** : par Weyl, |σ_k(A + E) − σ_k(A)| ≤ ‖E‖_2 ; le problème est donc
   parfaitement conditionné en absolu. Une méthode stable au sens inverse donne une erreur absolue ε σ_1.
7. **Coût et ordre d'assemblage de Q** : on applique H_1(H_2(⋯ H_n X)) en partant de la droite, sans
   former Q_B (question 5 du thème « Algorithme QR »).
8. **Pourquoi la précision des vecteurs singuliers dépend-elle de l'écart entre σ ?** Pour une σ multiple
   ou très proche d'une autre, seul le sous-espace est bien conditionné. C'est pourquoi on compare des
   projecteurs, et non des vecteurs. Ordre de grandeur : une perturbation E fait tourner le sous-espace
   singulier de dimension k d'un angle de l'ordre de ‖E‖/(σ_k − σ_{k+1}) (théorème de Wedin, analogue
   de Davis–Kahan pour les valeurs propres).
9. **Pourquoi plus rapides que `gesvd` mais plus lents que `gesdd` ?** Face à `gesvd` (même type
   d'algorithme), nos rotations agissent sur des matrices réelles n × n et non sur des vecteurs complexes
   de longueur m. `gesdd` utilise un autre algorithme (divide-and-conquer sur la bidiagonale) et des
   opérations par blocs de niveau 3 : la différence est de méthode, pas d'implémentation (§8).
10. **Combien coûtent les valeurs seules, et pourquoi ?** Étape 1 + O(n²) : aucune rotation
   accumulée, pas d'assemblage. Mesure : ×2,4 à ×3,7 plus rapides que la SVD complète (§5, point 3).
11. **Pourquoi ≈ 1,5 pas par valeur singulière ?** Décalage de Wilkinson : convergence en pratique
   cubique de e_{q−1}, et les autres e_k diminuent pendant ces pas, d'où 1,71 → 1,52 quand n croît (§3).

## 10. Application – qui a écrit ? (énoncé §5)

**Problème et modèle.** On dispose de pages manuscrites de chaque membre. Il s'agit de dire, à partir
d'un fragment d'écriture jamais vu, qui l'a écrit. C'est la méthode d'Eldén pour les chiffres
manuscrits (« Matrix Methods in Data Mining and Pattern Recognition », ch. 10 ; transparents
`HandwritingDigits.pdf`), transposée du chiffre au scripteur. Elle n'utilise que la SVD, les moindres
carrés et Eckart–Young.

**Données.** Pour chaque personne :
* `Prénom.pdf` : un texte libre (anglais, cours de fluides, deux fables de La Fontaine) ;
* `Prénom_commun.pdf` : le même texte recopié par tous, plus les chiffres et les deux alphabets.

**Données → matrices.** Prétraitement (`scripts/ecriture.py`, numpy et Pillow seulement) :
1. mise à l'échelle physique commune (150 points par pouce, quelle que soit la résolution du scan :
   de 189 à 315 points par pouce selon les pages) ;
2. **fond normalisé localement** : la page de Jérôme a un fond gris qui s'assombrit vers le bas, et un
   seuil global y prenait la moitié de la page pour de l'encre ;
3. seuil d'Otsu ;
4. **épaisseur de trait normalisée** (squelette de Zhang–Suen puis trait de 3 pixels), pour ne pas
   reconnaître le stylo ;
5. lignes trouvées par autocorrélation du profil (interligne) ;
6. fenêtres glissantes de 48 × 96 pixels (8 × 16 mm, 2 à 3 lettres), **masquées hors de la ligne**,
   réduites en 16 × 32.

Chaque personne i donne D_i ∈ R^{512 × N_i}, avec N_i ≈ 900–1900 et des colonnes normées.
La matrice est **réelle** : `svd` la détecte et prend le chemin réel (§5, point 15). Le U obtenu a des
parties imaginaires exactement nulles.

**Rôle de la SVD.** D_i = U_i Σ_i V_i^T.
* **u_k** (A2) : « traits propres » de la personne, une base orthonormée des formes de son écriture.
  u_1 ≈ la fenêtre moyenne (bande du corps de l'écriture) ; les suivants codent la position des
  jambages, des boucles et **l'inclinaison** (bandes obliques nettes chez Victor et Jérôme).
* **σ_k²** : énergie des fenêtres de i le long de u_k. Par Eckart–Young, span(U_{i,k}) est le
  sous-espace de dimension k qui approche le mieux, au sens des moindres carrés, toutes les fenêtres
  de i. A1 : la décroissance est lente (16 vecteurs captent un peu plus de la moitié de l'énergie), car
  une fenêtre glissante n'est pas invariante par translation et le sous-espace doit absorber les
  décalages.
* **v_k** : coordonnée de chaque fenêtre sur u_k (σ_k v_k(j) = u_k^T d_j). On n'en a pas besoin, d'où
  l'appel avec V = NULL : notre optimisation « vecteurs non demandés ⇒ coût réduit » sert ici.

**Décision.** Le résidu de moindres carrés r_i(y) = min_x ‖U_{i,k} x − y‖² = ‖y‖² − ‖U_{i,k}^T y‖²
(projection orthogonale). Une fenêtre ou un segment est attribué au plus petit résidu moyen. Comme
‖y‖ = 1, les résidus pour **tous** les k s'obtiennent d'un coup par une somme cumulée. k = 16 est
retenu d'après A3 : le plateau est large (8 à 32 donnent des résultats proches).

**Trois tests, du plus facile au plus honnête** (exactitude équilibrée, k = 16) :

| Test | 1 fenêtre (1,6 cm) | 5,8 cm | ligne entière | hasard |
|---|---|---|---|---|
| 1. texte libre, validation croisée par lignes | 61 % | 93 % | 92 % | 25 % |
| 2. texte commun, validation croisée | 56 % | 81 % | 88 % | 25 % |
| 3. appris sur le libre, testé sur le commun | 52 % | 73 % | 76 % | 25 % |
| contrôle : étiquettes de lignes mélangées | 20 % | 15 % | 21 % | 25 % |

* **Test 2** : le contenu est identique pour les 4 scripteurs, il ne peut donc pas expliquer la
  reconnaissance. Cela répond à l'objection « vous reconnaissez la langue ou le texte ».
* **Test 3** : autre texte, autre jour, autre scan. La baisse est attendue : une page ne suffit pas à
  couvrir toute la variabilité d'une écriture (vitesse, position, stylo). Le résultat reste 3 fois
  au-dessus du hasard sur une ligne.
* **Contrôle** : étiquettes mélangées → au niveau du hasard, et même un peu en dessous. Le classifieur
  n'apprend pas une structure fictive. Le léger biais vers le bas est connu pour ce type de test : une
  ligne de test d'étiquette (mélangée) L est retirée de la classe L, qui contient donc un peu moins
  d'écriture du vrai scripteur de cette ligne que les autres classes, et gagne un peu moins souvent.
* **Notre SVD et numpy donnent les mêmes décisions sur 100 % des fenêtres**, avec un écart sur σ de
  8·10⁻¹⁶ à 1,3·10⁻¹⁵ σ_1 et un écart entre projecteurs P_k (k = 16) de 1,7·10⁻¹⁴ à 1,0·10⁻¹³.

**Interprétation et limites.**
* *Biais d'acquisition.* Contrôle « encre brute » (épaisseur du stylo conservée) : 62 % contre 61 % à
  1,6 cm, 92 % dans les deux cas par ligne. Le stylo n'explique donc pas la reconnaissance ; la
  normalisation du trait reste une précaution.
* *Fuite entre lignes.* Une fenêtre plus haute que l'interligne contiendrait des morceaux des lignes
  voisines, qui sont en apprentissage, et gonflerait les scores. C'est pourquoi les fenêtres sont
  masquées hors de leur ligne (prétraitement, point 6).
* *Confusions* (A5, segments de 2,6 cm) : Victor (77 %) et Jean (73 %) sont les mieux reconnus, puis
  Henry (70 %) et Jérôme (61 %). Henry attire une bonne part des erreurs (17 % de Jean, 29 % de Jérôme) :
  son sous-espace est le plus « généraliste », il approche bien des fenêtres qui ne sont pas à lui. Au
  test 3, les erreurs vont aussi surtout vers Henry (44 % des lignes de Jérôme).
* *Conditionnement.* Les écarts σ_k/σ_{k+1} ≈ 1,01–1,03 sont petits. Chaque u_k individuel est donc
  sensible aux perturbations (erreur ∝ ‖E‖/écart), mais le sous-espace complet U_{i,k} et la décision
  le sont beaucoup moins. Les erreurs d'arrondi (10⁻¹⁵) sont négligeables devant l'échantillonnage :
  changer de lignes d'apprentissage change bien plus U_{i,k}, d'où la courbe A3 bruitée et plate au-delà
  de k ≈ 8.
* *Sensibilité au bruit* (énoncé §5, point 4). Deux sources. (a) Bruit sur la fenêtre testée y :
  r_i(y) = ‖(I − P_i)y‖² varie peu avec y, |r_i(y) − r_i(y′)| ≤ 2‖y − y′‖ pour ‖y‖, ‖y′‖ ≤ 1, et la décision
  moyenne sur un segment lisse ce bruit (61 % pour une fenêtre, 92 % pour une ligne). (b) Bruit sur les
  données d'apprentissage : il fait tourner le sous-espace d'un angle de l'ordre de ‖E‖/(σ_k − σ_{k+1}),
  potentiellement grand ici puisque l'écart relatif n'est que de 0,5 à 3 % (voir *Conditionnement*), mais la décision dépend peu du sous-espace exact (plateau k = 8 à 32).
  Mesure directe : test 3 (autre texte, autre jour, autre scan) à 76 % par ligne, et contrôle encre
  brute identique au trait normalisé.
* *Coût.* Une SVD de 512 × 1500 (V non demandé) prend ≈ 0,35 s avec notre code, contre ≈ 0,3 s avec
  numpy (0,28–0,39 s contre 0,20–0,31 s selon le scripteur). Le coût est en
  O(512² N_i) par personne, une fois pour toutes ; une décision ne coûte que 512 k opérations par
  fenêtre.
* *Données.* Une ou deux pages par personne. On ne mesure pas la résistance à une imitation volontaire.
