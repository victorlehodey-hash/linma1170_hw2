"""Validation de notre svd (enonce, section 4).

Produit resultats/validation.md et resultats/figures/V*.png :
  V1 : tableau des matrices de test (nos mesures et celles de LAPACK via numpy) ;
  V2 : evolution des erreurs avec la taille ;
  V3 : SVD contre valeurs propres de A^*A, conditionnement croissant ;
  V4 : erreur sur chaque sigma_k pour kappa = 1e14.
Usage : make && python3 scripts/validation.py
"""
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import interface
from outils import EPS, gaussienne, geometrique, mesures, prescrite, unitaireAleatoire

RES = Path(__file__).resolve().parent.parent / "resultats"
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(1170)
lignes = []


def ligne(nom, A, sRef=None, sousEspaces=None):
    """Mesures pour notre code et pour numpy (LAPACK zgesdd) sur la meme matrice."""
    U, s, V = interface.svd(A)
    st = interface.stats()
    Un, sn, Vhn = np.linalg.svd(A, full_matrices=False)
    ref = sn if sRef is None else sRef
    nous = mesures(A, U, s, V, ref)
    lapack = mesures(A, Un, sn, Vhn.conj().T, ref)
    extra = ""
    if sousEspaces is not None:
        # Valeurs singulieres multiples : seuls les sous-espaces sont determines.
        # On compare les projecteurs orthogonaux ||U_I U_I^* - Q_I Q_I^*||_2.
        Q1, groupes = sousEspaces
        e = max(np.linalg.norm(U[:, g] @ U[:, g].conj().T - Q1[:, g] @ Q1[:, g].conj().T, 2)
                for g in groupes)
        extra = f"projecteurs : {e:.1e}"
    m, n = A.shape
    typ = "C" if np.iscomplexobj(A) and np.any(A.imag) else "R"
    lignes.append((nom, f"{m}x{n} {typ}", *nous, *lapack, st["nbPas"], extra))
    return nous


def tableau():
    # Matrices aleatoires, toutes les formes demandees.
    ligne("aleatoire carree", gaussienne(rng, 300, 300))
    ligne("aleatoire carree reelle", gaussienne(rng, 300, 300, complexe=False))
    ligne("m > n", gaussienne(rng, 400, 150))
    ligne("m < n", gaussienne(rng, 150, 400))
    ligne("m >> n", gaussienne(rng, 3000, 20))
    ligne("m << n, reelle", gaussienne(rng, 20, 3000, complexe=False))
    ligne("une seule ligne", gaussienne(rng, 1, 500))
    ligne("une seule colonne", gaussienne(rng, 500, 1))

    # Valeurs singulieres prescrites, progression geometrique jusqu'a kappa = 1e14.
    for kappa in (1e4, 1e8, 1e14):
        sig = geometrique(120, kappa)
        A, _, _ = prescrite(rng, 200, 120, sig)
        ligne(f"sigma geometriques, kappa = {kappa:.0e}", A, sRef=sig)

    # Valeurs singulieres multiples : 3 fois 5, 4 fois 2, puis 1/k.
    sig = np.concatenate([[5.0] * 3, [2.0] * 4, 1.0 / np.arange(2, 75)])
    A, Q1, _ = prescrite(rng, 100, 80, sig)
    ligne("sigma multiples (5 x3, 2 x4)", A, sRef=sig, sousEspaces=(Q1, [slice(0, 3), slice(3, 7)]))

    # Rang deficient : rang 10.
    sig = np.concatenate([np.linspace(3, 1, 10), np.zeros(90)])
    A, _, _ = prescrite(rng, 120, 100, sig)
    ligne("rang 10 (120x100)", A, sRef=sig)
    sig = np.concatenate([np.linspace(3, 1, 10), np.zeros(90)])
    A, _, _ = prescrite(rng, 100, 100, sig, complexe=False)
    ligne("rang 10, carree reelle", A, sRef=sig)

    # Matrice nulle (residu absolu) et exemple de la section 3.1.
    ligne("matrice nulle", np.zeros((50, 30), dtype=complex), sRef=np.zeros(30))
    d = 1e-9
    ligne("exemple section 3.1, delta = 1e-9",
          np.array([[1, 1], [d, 0], [0, d]], dtype=complex), sRef=np.array([np.sqrt(2 + d * d), d]))

    t = ["| Matrice | Taille | Residu | ‖U*U−I‖ | ‖V*V−I‖ | max|Δσ|/σ₁ | LAPACK residu | LAPACK ‖U*U−I‖ "
         "| LAPACK ‖V*V−I‖ | LAPACK max|Δσ|/σ₁ | pas GK | Remarque |",
         "|---|---|" + "---|" * 10]
    for L in lignes:
        nom, taille, *v, pas, extra = L
        t.append(f"| {nom} | {taille} | " + " | ".join(f"{x:.1e}" for x in v)
                 + f" | {pas} | {extra} |")
    return "\n".join(t)


def croissance():
    """V2 : erreurs en fonction de n (matrices carrees complexes aleatoires)."""
    tailles = [25, 50, 100, 200, 400, 800]
    nous, lap = [], []
    for n in tailles:
        A = gaussienne(rng, n, n)
        U, s, V = interface.svd(A)
        Un, sn, Vhn = np.linalg.svd(A)
        nous.append(mesures(A, U, s, V, sn)[:3])
        lap.append(mesures(A, Un, sn, Vhn.conj().T)[:3])
    nous, lap = np.array(nous), np.array(lap)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    noms = ["résidu relatif", "‖U*U − I‖_F", "‖V*V − I‖_F"]
    for k, (nom, c) in enumerate(zip(noms, ["C0", "C1", "C2"])):
        ax.loglog(tailles, nous[:, k], "o-", color=c, label=f"notre svd : {nom}")
        ax.loglog(tailles, lap[:, k], "x--", color=c, alpha=0.6, label=f"LAPACK : {nom}")
    nn = np.array(tailles, float)
    ax.loglog(nn, EPS * nn, "k:", label="ε n")
    ax.loglog(nn, EPS * np.sqrt(nn), "k-.", alpha=0.5, label="ε √n")
    ax.set_xticks(tailles, [str(n) for n in tailles])
    ax.minorticks_off()
    ax.set_xlabel("n (matrices n × n complexes aléatoires)")
    ax.set_ylabel("erreur")
    ax.set_title("V2 – erreurs en fonction de la taille")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "V2_croissance.png", dpi=150)
    plt.close(fig)
    return tailles, nous, lap


def sigmaParAstarA(A):
    """Ce qu'il ne faut pas faire (section 3.1) : former A^*A puis ses valeurs propres."""
    lam = np.linalg.eigvalsh(A.conj().T @ A)[::-1]
    return np.sqrt(np.clip(lam, 0.0, None))


def comparaisonAstarA():
    """V3 : erreur relative sur sigma_min et erreur max sur sigma, kappa croissant."""
    n = 60
    kappas = 10.0 ** np.arange(0, 17)
    eMinSvd, eMinEig, eMaxSvd, eMaxEig = [], [], [], []
    for kappa in kappas:
        sig = geometrique(n, kappa)
        A, _, _ = prescrite(rng, n, n, sig)
        s = interface.svd(A, vecteurs=False)
        se = sigmaParAstarA(A)
        eMinSvd.append(abs(s[-1] - sig[-1]) / sig[-1])
        eMinEig.append(abs(se[-1] - sig[-1]) / sig[-1])
        eMaxSvd.append(np.max(np.abs(s - sig)))
        eMaxEig.append(np.max(np.abs(se - sig)))
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.loglog(kappas, eMinSvd, "o-", label="notre SVD")
    ax.loglog(kappas, eMinEig, "s-", label="valeurs propres de A*A")
    ax.loglog(kappas, EPS * kappas, "k:", label="ε κ  (ε σ₁/σ_min)")
    ax.loglog(kappas, EPS * kappas ** 2, "k--", alpha=0.6, label="ε κ²  (ε σ₁²/σ_min²)")
    ax.set_ylim(1e-17, 10)
    ax.set_xlabel("κ₂(A) = σ₁/σ_n   (n = 60, σ géométriques, σ₁ = 1)")
    ax.set_ylabel("|σ̂_min − σ_min| / σ_min")
    ax.set_title("V3 – précision de σ_min : SVD contre A*A")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "V3_svd_contre_AstarA.png", dpi=150)
    plt.close(fig)

    # V4 : erreur absolue sur chaque sigma_k, kappa = 1e14.
    sig = geometrique(n, 1e14)
    A, _, _ = prescrite(rng, n, n, sig)
    s = interface.svd(A, vecteurs=False)
    se = sigmaParAstarA(A)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.loglog(sig, np.abs(s - sig) + 1e-30, "o", ms=4, label="notre SVD")
    ax.loglog(sig, np.abs(se - sig) + 1e-30, "s", ms=4, label="valeurs propres de A*A")
    ax.loglog(sig, EPS * np.ones_like(sig), "k:", label="ε σ₁ (Weyl, stabilité inverse)")
    ax.loglog(sig, EPS / sig, "k--", alpha=0.6, label="ε σ₁² / σ_k (section 3.1)")
    ax.axvline(np.sqrt(EPS), color="gray", lw=0.8)
    ax.text(np.sqrt(EPS) * 1.3, 1e-3, "σ = √ε σ₁", fontsize=8, color="gray")
    ax.set_ylim(1e-19, 1)
    ax.set_xlabel("σ_k")
    ax.set_ylabel("|σ̂_k − σ_k|")
    ax.set_title("V4 – erreur absolue sur chaque σ_k, κ = 10¹⁴")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "V4_erreur_par_sigma.png", dpi=150)
    plt.close(fig)

    # Exemple de la section 3.1.
    d = 1e-9
    A = np.array([[1, 1], [d, 0], [0, d]], dtype=complex)
    return kappas, eMinSvd, eMinEig, interface.svd(A, vecteurs=False), sigmaParAstarA(A)


if __name__ == "__main__":
    md = ["# Validation (section 4)\n",
          "Toutes les quantités sont celles de l'énoncé ; « LAPACK » = `numpy.linalg.svd` "
          "sur la même matrice. Référence pour Δσ : σ exactes par construction quand elles sont "
          "connues, sinon celles de LAPACK. ε = 2,2e-16.\n",
          f"Machine : {platform.platform()}, Python {platform.python_version()}, numpy {np.__version__}.\n",
          "## V1 – matrices de test\n", tableau(), ""]
    tailles, nous, lap = croissance()
    md += ["## V2 – croissance avec la taille (figure `V2_croissance.png`)\n",
           "| n | résidu | ‖U*U−I‖ | ‖V*V−I‖ | LAPACK résidu | LAPACK ‖U*U−I‖ | LAPACK ‖V*V−I‖ |",
           "|---|---|---|---|---|---|---|"]
    for n, a, b in zip(tailles, nous, lap):
        md.append(f"| {n} | " + " | ".join(f"{x:.1e}" for x in (*a, *b)) + " |")
    kappas, eS, eE, s31, e31 = comparaisonAstarA()
    md += ["", "## V3 – SVD contre valeurs propres de A*A (figures `V3`, `V4`)\n",
           "| κ | erreur relative σ_min, notre SVD | erreur relative σ_min, A*A |", "|---|---|---|"]
    for k, a, b in zip(kappas, eS, eE):
        md.append(f"| {k:.0e} | {a:.1e} | {b:.1e} |")
    md += ["", f"Exemple de la section 3.1 (δ = 1e-9) : notre SVD donne σ = {s31[0]:.16g}, "
           f"{s31[1]:.6e} ; A*A donne σ = {e31[0]:.16g}, {e31[1]:.6e}.", ""]
    (RES / "validation.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))
