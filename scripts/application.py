"""Application : reconnaitre qui de nous a ecrit un texte manuscrit, par sous-espaces SVD.

Methode d'Elden (classification de chiffres manuscrits, cf. HandwritingDigits.pdf), transposee
du chiffre au scripteur :
  * chaque scripteur i fournit une matrice D_i (512 x N_i) dont les colonnes sont des fenetres
    de son ecriture (48 x 96 pixels a 150 points par pouce, reduites en 16 x 32 ; pages
    pretraitees par ecriture.py) ;
  * notre svd donne D_i = U_i S_i V_i^* ; les k premiers vecteurs singuliers a gauche U_i,k
    forment une base du sous-espace qui approche le mieux (Eckart-Young) les fenetres de i ;
  * une fenetre y (normee) est attribuee au scripteur de plus petit residu de moindres carres
        r_i(y) = min_x ||U_i,k x - y||^2 = ||y||^2 - ||U_i,k^T y||^2 ;
    un segment de texte est attribue au plus petit residu moyen de ses fenetres.

Donnees : sous-dossiers par personne contenant ses pages (suffixe _commun pour le texte recopie
par tous). Le nom des fichiers n'influence pas l'attribution du scripteur. Trois tests, du plus facile au plus exigeant :
  1. texte libre, validation croisee par lignes (5 plis : une ligne n'est jamais a la fois en
     apprentissage et en test) ;
  2. texte commun, validation croisee par lignes : le contenu est identique pour tous, il ne peut
     plus aider le classifieur ;
  3. libre -> commun : apprentissage sur la page libre, test sur la page commune (autre texte,
     autre seance, autre scan).
Produit resultats/application.md et resultats/figures/A*.png.
Usage : make && python3 scripts/application.py
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"          # avant l'import de numpy

import platform
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import ecriture as E
import interface

RACINE = Path(__file__).resolve().parent.parent
DONNEES = RACINE / "data" / "ecritures"
RES = RACINE / "resultats"
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)

K_MAX = 64                 # nombre maximal de vecteurs singuliers essayes
K_RETENU = 16              # valeur retenue pour les figures (voir A3)
PLIS = 5
GROUPES = [1, 2, 4, 8, 16, 32, 64]          # nombre de fenetres consecutives agregees
CM_PAR_PIXEL = 2.54 / E.DPI
COULEURS = ["C0", "C1", "C2", "C3", "C4", "C5"]


HAUTEUR, LARGEUR, PAS, REDUCTION = 48, 96, 8, 3   # parametres par defaut de E.fenetres
FORME = (HAUTEUR // REDUCTION, LARGEUR // REDUCTION)


def longueurCm(g):
    """Longueur de texte couverte par g fenetres consecutives."""
    return ((g - 1) * PAS + LARGEUR) * CM_PAR_PIXEL


# ---------------------------------------------------------------------------
# Donnees
# ---------------------------------------------------------------------------
def charger(normaliser=True):
    """{session : {prenom : [matrice 512 x n_l des fenetres de la ligne l, ...]}}, colonnes
    normees ; les pages d'une meme personne et session sont rassemblees."""
    donnees = {}
    for p, prenom, session in E.pagesApprentissage(DONNEES):
        image, lignes = E.pretraiter(p, normaliser)
        L = []
        for l in lignes:
            X, _ = E.fenetres(image, l)
            if X.shape[1] >= 5:
                L.append(X / np.linalg.norm(X, axis=0))
        donnees.setdefault(session, {}).setdefault(prenom, []).extend(L)
    return donnees


def base(D, k, reference=False):
    """k premiers vecteurs singuliers a gauche de D : notre svd (V non calcule), ou numpy."""
    if reference:
        return np.linalg.svd(D, full_matrices=False)[0][:, :k]
    U, _, _ = interface.svd(D, droite=False)
    assert np.max(np.abs(U.imag)) == 0.0        # D reelle : U reelle exactement
    return U.real[:, :k]


# ---------------------------------------------------------------------------
# Validation croisee
# ---------------------------------------------------------------------------
def validationCroisee(ecrivains, reference=False, melanger=None, kmax=K_MAX):
    """Residus de toutes les fenetres de test, pour tous les scripteurs et tous les k <= kmax.

    Renvoie une liste de (vrai scripteur, R) avec R[i, k-1, j] = residu de la fenetre j de la
    ligne pour le scripteur i et k vecteurs : tous les k d'un coup grace a une somme cumulee,
    car r_i,k(y) = 1 - sum_{l <= k} (u_l^T y)^2 pour ||y|| = 1.
    melanger : generateur aleatoire -> etiquettes des lignes permutees (test a l'aveugle).
    kmax est ramene au plus petit nombre de fenetres d'apprentissage (rang maximal de D_i)."""
    noms = list(ecrivains)
    lignes = [(i, j, X) for i, w in enumerate(noms) for j, X in enumerate(ecrivains[w])]
    etiquettes = np.array([i for i, _, _ in lignes])
    if melanger is not None:
        etiquettes = melanger.permutation(etiquettes)
    plis = np.array([j % PLIS for _, j, _ in lignes])
    sortie = []
    for f in range(PLIS):
        Ds = [np.hstack([X for (_, _, X), e, p in zip(lignes, etiquettes, plis) if e == i and p != f])
              for i in range(len(noms))]
        kk = min(kmax, min(D.shape[1] for D in Ds))
        bases = [base(D, kk, reference) for D in Ds]
        for (_, _, Y), e, p in zip(lignes, etiquettes, plis):
            if p == f:
                sortie.append((e, residus(bases, Y)))
    return noms, sortie


def residus(bases, Y):
    """R[i, k-1, j] = residu de la fenetre j pour le scripteur i avec k vecteurs."""
    return np.stack([1.0 - np.cumsum((B.T @ Y) ** 2, axis=0) for B in bases])


def transfert(apprentissage, test, noms, reference=False):
    """Apprentissage sur toutes les lignes d'une session, test sur une autre session."""
    bases = [base(np.hstack(apprentissage[w]), K_MAX, reference) for w in noms]
    return [(noms.index(w), residus(bases, Y)) for w in test if w in noms for Y in test[w]]


def decisions(sortie, k, g):
    """(vrais, predits) pour des segments de g fenetres consecutives (g = None : ligne entiere)."""
    vrais, predits = [], []
    for e, R in sortie:
        r = R[:, k - 1, :]
        n = r.shape[1]
        if g is None:
            segments = [r]
        else:
            segments = [r[:, a:a + g] for a in range(0, n - g + 1, g)]
        for s in segments:
            vrais.append(e)
            predits.append(int(np.argmin(s.mean(axis=1))))
    return np.array(vrais), np.array(predits)


def exactitude(vrais, predits, W):
    """Exactitude equilibree : moyenne des taux de reussite par scripteur (les pages n'ont pas
    la meme longueur, on ne veut pas favoriser le scripteur le plus prolixe)."""
    taux = [np.mean(predits[vrais == i] == i) for i in range(W) if np.any(vrais == i)]
    return float(np.mean(taux)) if taux else np.nan


def confusion(vrais, predits, W):
    C = np.zeros((W, W))
    for v, p in zip(vrais, predits):
        C[v, p] += 1
    return C / np.maximum(C.sum(axis=1, keepdims=True), 1)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def figureSpectres(ecrivains, noms):
    """A1 : decroissance des valeurs singulieres ; A2 : premiers vecteurs singuliers."""
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    U = {}
    controle = []
    for c, w in zip(COULEURS, noms):
        D = np.hstack(ecrivains[w])
        t0 = time.perf_counter()
        Uw, s, _ = interface.svd(D, droite=False)
        t1 = time.perf_counter()
        Un, sn, _ = np.linalg.svd(D, full_matrices=False)   # un seul appel !
        t2 = time.perf_counter()
        U[w] = Uw.real
        k = K_RETENU
        ecartSous = np.linalg.norm(Uw.real[:, :k] @ Uw.real[:, :k].T - Un[:, :k] @ Un[:, :k].T, 2)
        controle.append((w, D.shape, np.max(np.abs(s - sn)) / sn[0], ecartSous, s[k - 1] / s[k],
                         t1 - t0, t2 - t1))
        ax[0].semilogy(np.arange(1, len(s) + 1), s / s[0], color=c, label=w)
        ax[1].plot(np.arange(1, len(s) + 1), np.cumsum(s ** 2) / np.sum(s ** 2), color=c, label=w)
    ax[0].set_xlabel("k"); ax[0].set_ylabel("σ_k / σ_1"); ax[0].set_title("A1 – valeurs singulières de D_i")
    ax[1].set_xlabel("k"); ax[1].set_ylabel("Σ_{l≤k} σ_l² / ‖D_i‖_F²"); ax[1].set_title("énergie captée (Eckart–Young)")
    ax[1].axvline(K_RETENU, color="gray", lw=0.8, ls=":")
    for a in ax:
        a.grid(True, alpha=0.3); a.legend(fontsize=8)
        a.set_xlim(0, 120)
    fig.tight_layout(); fig.savefig(FIG / "A1_valeurs_singulieres.png", dpi=150); plt.close(fig)

    nb = 10
    fig, ax = plt.subplots(len(noms), nb, figsize=(nb * 1.3, len(noms) * 0.85))
    ax = np.atleast_2d(ax)
    for r, w in enumerate(noms):
        for k in range(nb):
            u = U[w][:, k]
            u = u * np.sign(u[np.argmax(np.abs(u))])            # signe arbitraire
            ax[r, k].imshow(u.reshape(FORME, order="F"), cmap="RdBu_r",
                            vmin=-np.abs(u).max(), vmax=np.abs(u).max())
            ax[r, k].set_xticks([]); ax[r, k].set_yticks([])
            if k == 0:
                ax[r, k].set_ylabel(w, fontsize=8)
            if r == 0:
                ax[r, k].set_title(f"u{k + 1}", fontsize=8)
    fig.suptitle("A2 – premiers vecteurs singuliers à gauche (« traits propres » de chaque scripteur)", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / "A2_traits_propres.png", dpi=150); plt.close(fig)
    return controle


def figureK(sortie, W):
    """A3 : exactitude en fonction de k pour plusieurs longueurs de texte."""
    ks = np.arange(1, K_MAX + 1)
    fig, ax = plt.subplots(figsize=(6.4, 4))
    tab = {}
    for g, c in zip([1, 8, 32, None], COULEURS):
        acc = [exactitude(*decisions(sortie, k, g), W) for k in ks]
        tab[g] = acc
        lib = "ligne entière" if g is None else f"{g} fenêtre{'s' if g > 1 else ''} ≈ {longueurCm(g):.1f} cm"
        ax.plot(ks, acc, color=c, label=lib)
    ax.axhline(1 / W, color="gray", ls="--", lw=0.8, label="hasard")
    ax.axvline(K_RETENU, color="gray", ls=":", lw=0.8)
    ax.set_xlabel("k (vecteurs singuliers par scripteur)"); ax.set_ylabel("exactitude équilibrée")
    ax.set_ylim(0, 1.02); ax.grid(True, alpha=0.3); ax.legend(fontsize=8)
    ax.set_title("A3 – exactitude en fonction de k (validation croisée par lignes)")
    fig.tight_layout(); fig.savefig(FIG / "A3_exactitude_k.png", dpi=150); plt.close(fig)
    return tab


def figureKMax(sortie, W):
    """A7 : comme A3, mais k jusqu'a son maximum (dimension des fenetres, 512) : au-dela du
    pic, chaque sous-espace approche aussi l'ecriture des autres ; a k = 512, U_k U_k^T = I,
    tous les residus sont nuls et la decision tombe au niveau du hasard."""
    kmax = sortie[0][1].shape[1]
    ks = np.arange(1, kmax + 1)
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    tab = {}
    for g, c in zip([1, 8, 32, None], COULEURS):
        acc = np.array([exactitude(*decisions(sortie, k, g), W) for k in ks])
        tab[g] = acc
        lib = "ligne entière" if g is None else f"{g} fenêtre{'s' if g > 1 else ''} ≈ {longueurCm(g):.1f} cm"
        ax.plot(ks, acc, color=c, lw=1.6, label=lib)
        kb = int(np.nanargmax(acc))
        ax.plot(ks[kb], acc[kb], "o", ms=6, color=c, mec="white", mew=1.5, zorder=5)
    ax.axhline(1 / W, color="gray", ls="--", lw=0.8, label="hasard")
    ax.axvline(K_RETENU, color="gray", ls=":", lw=0.8)
    ax.text(K_RETENU * 1.08, 0.97, f"k = {K_RETENU} retenu", color="gray", fontsize=8)
    ax.text(kmax * 0.97, 0.05, f"k = {kmax} : U_k U_kᵀ = I,\nrésidus tous nuls", color="gray",
            fontsize=8, ha="right")
    ax.set_xscale("log", base=2)
    ticks = [t for t in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512) if t <= kmax]
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.set_xlim(1, kmax)
    ax.set_xlabel("k (vecteurs singuliers par scripteur, échelle log)"); ax.set_ylabel("exactitude équilibrée")
    ax.set_ylim(0, 1.02); ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="lower left", ncol=2)
    ax.set_title(f"A7 – k jusqu'à {kmax} : trop de vecteurs singuliers (point = meilleur k)")
    fig.tight_layout(); fig.savefig(FIG / "A7_exactitude_k_max.png", dpi=150); plt.close(fig)
    return tab


def figureLongueur(courbes):
    """A4 : exactitude en fonction de la longueur de texte (k = K_RETENU).
    courbes : [(libelle, sortie, nombre de classes)]."""
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    x = [longueurCm(g) for g in GROUPES]
    styles = ["o-", "D-", "v-", "s--", "^:"]
    for (lib, sortie, W), c, st in zip(courbes, COULEURS, styles):
        ax.plot(x, [exactitude(*decisions(sortie, K_RETENU, g), W) for g in GROUPES], st,
                color=c, label=f"{lib} (hasard {100 / W:.0f} %)")
    ax.axhline(1 / courbes[0][2], color="gray", ls="--", lw=0.8)
    ax.set_xticks([v for v in x if v > 2.5 or v == x[0]], [f"{v:.1f}" for v in x if v > 2.5 or v == x[0]])
    ax.set_xlabel("longueur de texte analysée (cm)"); ax.set_ylabel("exactitude équilibrée")
    ax.set_ylim(0, 1.02); ax.grid(True, alpha=0.3); ax.legend(fontsize=7, loc="lower right")
    ax.set_title(f"A4 – combien d'écriture faut-il ? (k = {K_RETENU})")
    fig.tight_layout(); fig.savefig(FIG / "A4_exactitude_longueur.png", dpi=150); plt.close(fig)


def figureConfusion(panneaux, noms):
    """A5 : matrices de confusion ; panneaux = [(titre, sortie, g)]."""
    W = len(noms)
    fig, ax = plt.subplots(1, len(panneaux), figsize=(4 * len(panneaux), 3.7))
    for a, (titre, sortie, g) in zip(np.atleast_1d(ax), panneaux):
        C = confusion(*decisions(sortie, K_RETENU, g), W)
        presents = sorted(set(e for e, _ in sortie))
        C = C[presents]
        a.imshow(C, cmap="Blues", vmin=0, vmax=1)
        for i in range(C.shape[0]):
            for j in range(W):
                a.text(j, i, f"{100 * C[i, j]:.0f}", ha="center", va="center",
                       color="white" if C[i, j] > 0.5 else "black", fontsize=9)
        a.set_xticks(range(W), noms, fontsize=8)
        a.set_yticks(range(len(presents)), [noms[i] for i in presents], fontsize=8)
        a.set_xlabel("prédit"); a.set_ylabel("vrai"); a.set_title(titre, fontsize=9)
    fig.suptitle(f"A5 – matrices de confusion (%), k = {K_RETENU}", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "A5_confusion.png", dpi=150); plt.close(fig)


def figureExemple(noms):
    """A6 : une ligne de test par scripteur, chaque fenetre coloriee selon le scripteur predit
    (modele appris sans cette ligne)."""
    W = len(noms)
    fig, ax = plt.subplots(W, 1, figsize=(9, 1.25 * W))
    ax = np.atleast_1d(ax)
    for r, w in enumerate(noms):
        pages = {pr: p for p, pr, s in E.pagesApprentissage(DONNEES) if s == "libre"}
        image, lignes = E.pretraiter(pages[w])
        # ligne de test : la plus longue du pli 2 (evite titres et lignes courtes)
        candidats = [t for t in range(len(lignes)) if t % PLIS == 2 % PLIS] or [0]
        j = max(candidats, key=lambda t: E.fenetres(image, lignes[t])[0].shape[1])
        bases = []
        for v in noms:
            img, L = (image, lignes) if v == w else E.pretraiter(pages[v])
            D = [E.fenetres(img, l)[0] for t, l in enumerate(L) if not (v == w and t % PLIS == j % PLIS)]
            D = np.hstack([X / np.linalg.norm(X, axis=0) for X in D if X.shape[1] >= 5])
            bases.append(base(D, K_RETENU))
        c, haut, bas = lignes[j]
        Y, xs = E.fenetres(image, lignes[j])
        Y = Y / np.linalg.norm(Y, axis=0)
        pred = np.argmin(np.stack([1 - ((B.T @ Y) ** 2).sum(axis=0) for B in bases]), axis=0)
        ax[r].imshow(1 - image[c - 30:c + 30], cmap="gray", aspect="auto")
        for x, p in zip(xs, pred):           # une case par fenetre, sous la ligne, a son centre
            ax[r].add_patch(plt.Rectangle((x + LARGEUR // 2 - 4, 63), 8, 8, color=COULEURS[p], clip_on=False))
        ax[r].set_ylim(73, 0)
        ax[r].set_yticks([]); ax[r].set_xticks([])
        ax[r].set_ylabel(w, fontsize=8)
        ax[r].set_xlim(xs.min() - 5, xs.max() + LARGEUR + 5)
    poignees = [plt.Rectangle((0, 0), 1, 1, color=COULEURS[i]) for i in range(W)]
    fig.legend(poignees, noms, loc="upper right", fontsize=8, ncol=W)
    fig.suptitle(f"A6 – décision fenêtre par fenêtre sur une ligne non apprise (k = {K_RETENU})", fontsize=9, x=0.35)
    fig.tight_layout(); fig.savefig(FIG / "A6_exemple_lignes.png", dpi=150); plt.close(fig)


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    donnees = charger(normaliser=True)
    libre, commun = donnees["libre"], donnees.get("commun", {})
    noms = list(libre)
    W = len(noms)
    md = ["# Application – qui a écrit ? (identification du scripteur par sous-espaces SVD)\n",
          f"Machine : {platform.platform()}, numpy {np.__version__}.\n",
          f"Fenêtres {HAUTEUR}×{LARGEUR} pixels à {E.DPI} points par pouce ({HAUTEUR * CM_PAR_PIXEL * 10:.0f} mm × "
          f"{LARGEUR * CM_PAR_PIXEL * 10:.0f} mm), pas de {PAS} pixels, réduites en {FORME[0]}×{FORME[1]} : vecteurs de "
          f"R^{FORME[0] * FORME[1]}.\n",
          "| Scripteur | lignes (libre) | fenêtres (libre) | lignes (commun) | fenêtres (commun) |",
          "|---|---|---|---|---|"]
    for w in noms:
        c = commun.get(w, [])
        md.append(f"| {w} | {len(libre[w])} | {sum(X.shape[1] for X in libre[w])} | "
                  f"{len(c) or '—'} | {sum(X.shape[1] for X in c) or '—'} |")

    controle = figureSpectres(libre, noms)
    md += ["", "## Vérification de notre svd (numpy.linalg.svd comme référence, pages libres)\n",
           "| Scripteur | D_i | max|Δσ|/σ₁ | ‖P_k − P_k^ref‖₂ (k = 16) | σ_k/σ_{k+1} | notre svd (s) | numpy (s) |",
           "|---|---|---|---|---|---|---|"]
    for w, sh, es, ep, gap, t1, t2 in controle:
        md.append(f"| {w} | {sh[0]}×{sh[1]} | {es:.1e} | {ep:.1e} | {gap:.3f} | {t1:.2f} | {t2:.2f} |")

    # Test 1 : texte libre (+ controles)
    # k jusqu'a la dimension des fenetres (A7) ; les k <= K_MAX donnent les memes residus qu'avant
    _, sortie = validationCroisee(libre, kmax=FORME[0] * FORME[1])
    _, sortieRef = validationCroisee(libre, reference=True)
    _, sortieBrut = validationCroisee(charger(normaliser=False)["libre"])
    _, sortieHasard = validationCroisee(libre, melanger=np.random.default_rng(1170))
    tabK = figureK(sortie, W)
    tabKMax = figureKMax(sortie, W)
    courbes = [("1. texte libre, validation croisée", sortie, W)]
    panneaux = [("texte libre, 8 fenêtres", sortie, 8)]

    # Tests 2 et 3 : texte commun (si au moins deux scripteurs l'ont fourni)
    nomsC = [w for w in noms if w in commun]
    if len(nomsC) >= 2:
        _, sortieC = validationCroisee({w: commun[w] for w in nomsC})
        sortieLC = transfert(libre, commun, noms)
        courbes += [("2. texte commun, validation croisée", sortieC, len(nomsC)),
                    ("3. appris sur libre, testé sur commun", sortieLC, W)]
        panneaux += [("appris libre → testé commun, ligne", sortieLC, None)]
    courbes += [("contrôle : encre brute (stylo conservé)", sortieBrut, W),
                ("contrôle : étiquettes mélangées", sortieHasard, W)]
    figureLongueur(courbes)
    figureConfusion(panneaux, noms)
    figureExemple(noms)

    md += ["", f"## Test 1 – texte libre : exactitude équilibrée selon k (validation croisée, {PLIS} plis)\n",
           f"| k | 1 fenêtre ({longueurCm(1):.1f} cm) | 8 fenêtres ({longueurCm(8):.1f} cm) | "
           f"32 fenêtres ({longueurCm(32):.1f} cm) | ligne entière |",
           "|---|---|---|---|---|"]
    for k in [1, 2, 4, 8, 16, 32, 64]:
        md.append(f"| {k} | " + " | ".join(f"{tabK[g][k - 1]:.3f}" for g in [1, 8, 32, None]) + " |")
    kmaxA7 = len(tabKMax[None])
    md += ["", f"## Test 1 bis – k jusqu'à {kmaxA7} (figure A7)\n",
           "Même validation croisée que le test 1. Au-delà du pic, chaque sous-espace approche aussi l'écriture "
           f"des autres ; à k = {kmaxA7}, U_k U_kᵀ = I : tous les résidus sont nuls et la décision tombe au hasard.\n",
           "| k | 1 fenêtre | 8 fenêtres | 32 fenêtres | ligne entière |",
           "|---|---|---|---|---|"]
    for k in [1, 4, 16, 64, 128, 256, 384, 500, 511, 512]:
        if k <= kmaxA7:
            md.append(f"| {k} | " + " | ".join(f"{tabKMax[g][k - 1]:.3f}" for g in [1, 8, 32, None]) + " |")
    md.append("| meilleur k | " + " | ".join(
        f"{int(np.nanargmax(tabKMax[g])) + 1} ({np.nanmax(tabKMax[g]):.3f})" for g in [1, 8, 32, None]) + " |")
    md += ["", f"## Tous les tests selon la longueur de texte (k = {K_RETENU})\n",
           "| longueur (cm) | " + " | ".join(f"{lib} (hasard {100 / n:.0f} %)" for lib, _, n in courbes)
           + " | 1. avec numpy comme SVD |",
           "|---|" + "---|" * (len(courbes) + 1)]
    for g in GROUPES + [None]:
        vals = [exactitude(*decisions(s, K_RETENU, g), n) for _, s, n in courbes]
        vals.append(exactitude(*decisions(sortieRef, K_RETENU, g), W))
        lib = "ligne entière" if g is None else f"{longueurCm(g):.1f}"
        md.append(f"| {lib} | " + " | ".join(f"{v:.3f}" for v in vals) + " |")
    v1, p1 = decisions(sortie, K_RETENU, 1)
    v2, p2 = decisions(sortieRef, K_RETENU, 1)
    md += ["", f"Décisions identiques avec notre svd et avec numpy : {np.mean(p1 == p2) * 100:.2f} % des fenêtres.",
           f"Textes communs disponibles : {', '.join(nomsC) if nomsC else 'aucun'}.",
           "Un segment de g fenêtres n'existe que sur une ligne assez longue : pour les grands g, les lignes "
           "courtes (titres, fins de paragraphe) sont exclues, d'où un score parfois supérieur à « ligne entière ».", ""]
    (RES / "application.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))