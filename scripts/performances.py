"""Performances (enonce, section 4).

Produit resultats/performances.md et resultats/figures/P*.png :
  P1 : temps contre n (SVD complete, valeurs seules, LAPACK), pente 3 ;
  P2 : repartition du temps entre les etapes ;
  P3 : nombre de pas de Golub-Kahan par valeur singuliere ;
  P4 : cout lineaire en m a n fixe (O(m n^2)).
LAPACK gesdd (= numpy.linalg.svd) utilise diviser pour regner sur la
bidiagonale ; gesvd (scipy, si installe) utilise, comme nous, l'iteration QR
de Golub-Kahan : c'est la comparaison a algorithme egal. Le chemin reel de
svd (matrices a parties imaginaires nulles) est mesure a part.
LAPACK est limite a un seul coeur pour une comparaison equitable (notre code est
sequentiel). Usage : make && python3 scripts/performances.py
"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = "1"          # avant l'import de numpy

import time
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import interface
from outils import gaussienne

try:                                     # gesvd : meme algorithme que le notre
    import scipy.linalg as sla
except ImportError:
    sla = None

RES = Path(__file__).resolve().parent.parent / "resultats"
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(1170)
REPETITIONS = 3


def chronoStats(f, avec_stats=False):
    """Meilleur temps sur REPETITIONS appels (et stats correspondantes si demande)."""
    best = np.inf
    best_st = None
    for _ in range(REPETITIONS):
        t = time.perf_counter()
        f()
        dt = time.perf_counter() - t
        if dt < best:
            best = dt
            if avec_stats:
                best_st = interface.stats()
    return (best, best_st) if avec_stats else best


def mesurerTailles(tailles):
    interface.svd(gaussienne(rng, 50, 50))   # prechauffage CPU
    lignes = []
    for n in tailles:
        A = gaussienne(rng, n, n)
        tC, st = chronoStats(lambda: interface.svd(A), avec_stats=True)
        tV = chronoStats(lambda: interface.svd(A, vecteurs=False))
        tL = chronoStats(lambda: np.linalg.svd(A, full_matrices=False))
        tLv = chronoStats(lambda: np.linalg.svd(A, compute_uv=False))
        tG = (chronoStats(lambda: sla.svd(A, full_matrices=False, lapack_driver="gesvd"))
              if sla is not None else np.nan)
        Ar = np.ascontiguousarray(A.real)
        tR = chronoStats(lambda: interface.svd(Ar))
        tLR = chronoStats(lambda: np.linalg.svd(Ar, full_matrices=False))
        lignes.append(dict(n=n, complete=tC, valeurs=tV, lapack=tL, lapackValeurs=tLv,
                           gesvd=tG, reelle_complete=tR, lapackReelle=tLR,
                           bidiag=st["bidiag"], reelle=st["reelle"], qr=st["qr"],
                           assemblage=st["assemblage"], pas=st["nbPas"]))
        print(f"n = {n:5d} : complete {tC:7.3f} s, valeurs {tV:7.3f} s, "
              f"LAPACK {tL:7.3f} s / {tLv:7.3f} s, gesvd {tG:7.3f} s, "
              f"reelle {tR:7.3f} s (LAPACK {tLR:7.3f} s), pas/n = {st['nbPas'] / n:.2f}")
    return lignes


def pente(x, y):
    """Pente de la droite des moindres carres en echelle log-log (grandes tailles)."""
    return np.polyfit(np.log(x), np.log(y), 1)[0]


def figures(L):
    n = np.array([l["n"] for l in L], float)
    tc = np.array([l["complete"] for l in L])
    tv = np.array([l["valeurs"] for l in L])
    tl = np.array([l["lapack"] for l in L])
    tlv = np.array([l["lapackValeurs"] for l in L])

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.loglog(n, tc, "o-", label="notre svd, U et V")
    ax.loglog(n, tv, "s-", label="notre svd, valeurs seules")
    ax.loglog(n, tl, "o--", alpha=0.7, label="LAPACK (numpy, 1 cœur), U et V")
    ax.loglog(n, tlv, "s--", alpha=0.7, label="LAPACK, valeurs seules")
    tg = np.array([l["gesvd"] for l in L])
    if np.all(np.isfinite(tg)):
        ax.loglog(n, tg, "^--", alpha=0.7, label="LAPACK gesvd (QR, comme nous), U et V")
    ax.loglog(n, tc[-1] * (n / n[-1]) ** 3, "k:", label="pente 3")
    ax.set_xlabel("n (matrices n × n complexes)")
    ax.set_ylabel("temps (s)")
    ax.set_title("P1 – temps de calcul")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "P1_temps.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    bas = np.zeros(len(L))
    total = np.array([l["bidiag"] + l["reelle"] + l["qr"] + l["assemblage"] for l in L])
    for cle, nom in [("bidiag", "1. bidiagonalisation"), ("reelle", "2. bidiagonale réelle"),
                     ("qr", "3. QR + rotations"), ("assemblage", "4. tri + assemblage U, V")]:
        part = np.array([l[cle] for l in L]) / total
        ax.bar([str(int(x)) for x in n], part, bottom=bas, label=nom)
        bas += part
    ax.set_xlabel("n")
    ax.set_ylabel("fraction du temps (SVD complète)")
    ax.set_title("P2 – répartition du temps entre les étapes")
    ax.set_ylim(0, 1.22)
    ax.legend(fontsize=8, loc="upper center", ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "P2_etapes.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.plot(n, [l["pas"] / l["n"] for l in L], "o-")
    ax.set_xlabel("n")
    ax.set_ylabel("pas de Golub–Kahan / valeur singulière")
    ax.set_ylim(0, 3)
    ax.set_title("P3 – nombre de pas par valeur singulière")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "P3_pas.png", dpi=150)
    plt.close(fig)
    return pente(n[-4:], tc[-4:]), pente(n[-4:], tv[-4:])


def coutEnM(n=200, ms=(200, 400, 800, 1600, 3200)):
    """P4 : a n fixe, le cout O(m n^2) doit etre lineaire en m."""
    t = []
    for m in ms:
        A = gaussienne(rng, m, n)
        t.append(chronoStats(lambda: interface.svd(A)))
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.loglog(ms, t, "o-", label=f"notre svd, n = {n}")
    ax.loglog(ms, t[-1] * np.array(ms) / ms[-1], "k:", label="pente 1")
    ax.set_xlabel("m")
    ax.set_ylabel("temps (s)")
    ax.set_title("P4 – coût linéaire en m (m ≥ n fixé)")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIG / "P4_cout_m.png", dpi=150)
    plt.close(fig)
    return list(ms), t


if __name__ == "__main__":
    L = mesurerTailles([100, 200, 300, 400, 600, 800, 1000])
    pc, pv = figures(L)
    ms, tm = coutEnM()
    md = ["# Performances (section 4)\n",
          "Matrices carrées complexes aléatoires, meilleur temps sur 3 essais. LAPACK = "
          "`numpy.linalg.svd` (gesdd, diviser pour régner) limité à 1 cœur (notre code est séquentiel). "
          "gesvd = `scipy.linalg.svd(..., lapack_driver='gesvd')`, qui utilise comme nous l'itération QR "
          "de Golub–Kahan : c'est la comparaison à algorithme égal.\n",
          f"Machine : {platform.platform()}, Python {platform.python_version()}, numpy {np.__version__}.\n",
          "| n | complète (s) | valeurs seules (s) | rapport | LAPACK complète (s) | LAPACK valeurs (s) "
          "| notre / LAPACK | gesvd complète (s) | notre / gesvd | 1. bidiag | 2. réelle | 3. QR | 4. assemblage | pas GK / σ |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for l in L:
        md.append(f"| {l['n']} | {l['complete']:.3f} | {l['valeurs']:.3f} | "
                  f"{l['complete'] / l['valeurs']:.1f} | {l['lapack']:.3f} | {l['lapackValeurs']:.3f} | "
                  f"{l['complete'] / l['lapack']:.1f} | {l['gesvd']:.3f} | {l['complete'] / l['gesvd']:.2f} | "
                  f"{l['bidiag']:.3f} | {l['reelle']:.4f} | "
                  f"{l['qr']:.3f} | {l['assemblage']:.3f} | {l['pas'] / l['n']:.2f} |")
    md += ["", "## Matrices réelles (chemin réel de svd)\n",
           "| n | notre svd complète, A complexe (s) | notre svd complète, A réelle (s) | gain | LAPACK réelle (s) |",
           "|---|---|---|---|---|"]
    for l in L:
        md.append(f"| {l['n']} | {l['complete']:.3f} | {l['reelle_complete']:.3f} | "
                  f"{l['complete'] / l['reelle_complete']:.1f} | {l['lapackReelle']:.3f} |")
    md += ["", f"Pente log-log (4 plus grandes tailles) : SVD complète {pc:.2f}, valeurs seules {pv:.2f}.",
           "", f"Coût en m à n = 200 (P4) : " + ", ".join(f"m = {m} : {t:.3f} s" for m, t in zip(ms, tm)), ""]
    (RES / "performances.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))
