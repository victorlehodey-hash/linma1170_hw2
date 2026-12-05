"""Qui a ecrit cette page ?

Usage (depuis le dossier linma1170_hw2, apres `make`) ; GUILLEMETS si le chemin contient des espaces :
    python3 scripts/qui_a_ecrit.py "chemin/vers/page.pdf"        (PDF Genius Scan, PNG ou JPG)
    python3 scripts/qui_a_ecrit.py page.pdf --k 16 --sans-figure

1. Apprentissage : un sous-espace SVD (k vecteurs singuliers a gauche, notre svd) par scripteur,
   calcule sur les pages de data/ecritures/ (texte libre et texte commun ; --documents limite
   le nombre de pages utilisees par personne).
   Si la page testee se trouve elle-meme dans data/ecritures/ (meme contenu exact), elle est
   EXCLUE de l'apprentissage : on ne teste jamais sur ce qu'on a appris.
2. Test : chaque fenetre de la page est attribuee au scripteur de plus petit residu de moindres
   carres ; chaque ligne et la page entiere au plus petit residu moyen.
3. Figure resultats/qui_a_ecrit_<page>.png : la page, chaque fenetre coloriee selon le scripteur
   reconnu.
"""
import argparse
import hashlib
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ecriture as E          # noqa: E402
from application import COULEURS, DONNEES, FIG, K_RETENU, LARGEUR, base   # noqa: E402

def empreinte(chemin):
    return hashlib.sha256(Path(chemin).read_bytes()).hexdigest()


def fenetresNormees(image, ligne):
    X, xs = E.fenetres(image, ligne)
    if X.shape[1] == 0:
        return X, xs
    return X / np.linalg.norm(X, axis=0), xs


def apprendre(exclure, k, documents=None, exclure_commun=False):
    """Bases U_k par personne, apprises sur un nombre optionnel de pages."""
    candidats, exclues_test, exclues_commun = {}, [], []
    for p, prenom, session in E.pagesApprentissage(DONNEES):
        if exclure_commun and session == "commun":
            exclues_commun.append(p.name)
            continue
        candidats.setdefault(prenom, []).append(p)

    fenetres, pages = {}, {}
    for prenom, fichiers in candidats.items():
        selection = []
        for p in fichiers:
            if empreinte(p) == exclure:
                exclues_test.append(p.name)
            else:
                selection.append(p)
        if documents is not None:
            selection = selection[:documents]
        pages[prenom] = []
        for p in selection:
            image, lignes = E.pretraiter(p)
            for l in lignes:
                X, _ = fenetresNormees(image, l)
                if X.shape[1] >= 5:
                    fenetres.setdefault(prenom, []).append(X)
            pages[prenom].append(p.name)

    noms = sorted(fenetres)
    bases = {w: base(np.hstack(fenetres[w]), k) for w in noms}
    return noms, bases, pages, exclues_test, exclues_commun, sorted(set(candidats) - set(noms))

def main():
    parser = argparse.ArgumentParser(description="Qui a écrit cette page ?")
    parser.add_argument("fichier", help="page à tester (PDF Genius Scan, PNG ou JPG d'une page A4)")
    parser.add_argument("--k", type=int, default=K_RETENU, help=f"vecteurs singuliers par scripteur (défaut {K_RETENU})")
    parser.add_argument("--documents", type=int, metavar="N",
                        help="nombre maximal de pages d'apprentissage par personne (défaut : toutes)")
    parser.add_argument("--sans-figure", action="store_true", help="ne pas produire la figure")
    args = parser.parse_args()
    if args.documents is not None and args.documents < 1:
        parser.error("--documents doit être supérieur ou égal à 1")
    cible = Path(args.fichier)
    if not cible.exists():
        sys.exit(f"Fichier introuvable : {cible}")

    limite = "toutes les pages" if args.documents is None else f"au plus {args.documents} page(s) par personne"
    print(f"Apprentissage (k = {args.k}, {limite}) :")
    est_commun = cible.stem.lower().endswith("_commun")
    noms, bases, pages, exclues_test, exclues_commun, sans = apprendre(
        empreinte(cible), args.k, args.documents, est_commun
    )
    for w in noms:
        print(f"  {w:10s} {len(pages[w])} document(s) : {', '.join(pages[w])}")
    for e in exclues_test:
        print(f"  (page exclue de l'apprentissage car c'est la page testée : {e})")
    if exclues_commun:
        print(f"  (session commune exclue pour éviter le biais de texte identique : {', '.join(exclues_commun)})")
    if sans:
        print(f"  Attention : plus aucune page d'apprentissage pour {', '.join(sans)}, "
              "qui ne peut donc pas être reconnu.")

    image, lignes = E.pretraiter(cible)
    B = [bases[w] for w in noms]
    resLignes, toutes, dessin = [], [], []
    for l in lignes:
        Y, xs = fenetresNormees(image, l)
        if Y.shape[1] < 5:
            continue
        R = np.stack([1.0 - ((Bw.T @ Y) ** 2).sum(axis=0) for Bw in B])   # W x n residus
        resLignes.append(R.mean(axis=1))
        toutes.append(R)
        dessin.append((l, xs, np.argmin(R, axis=0)))
    if not toutes:
        sys.exit("Aucune ligne d'écriture détectée sur cette page.")
    R = np.hstack(toutes)
    moyen = R.mean(axis=1)
    votesFen = np.bincount(np.argmin(R, axis=0), minlength=len(noms)) / R.shape[1]
    votesLig = np.bincount([int(np.argmin(r)) for r in resLignes], minlength=len(noms)) / len(resLignes)
    ordre = np.argsort(moyen)

    print(f"\nPage : {cible.name} — {len(resLignes)} lignes, {R.shape[1]} fenêtres\n")
    print(f"  {'scripteur':10s} {'résidu moyen':>13s} {'lignes gagnées':>15s} {'fenêtres gagnées':>17s}")
    for i in ordre:
        print(f"  {noms[i]:10s} {moyen[i]:13.4f} {100 * votesLig[i]:14.0f} % {100 * votesFen[i]:16.0f} %")
    meilleur, second = ordre[0], ordre[1] if len(ordre) > 1 else ordre[0]
    ecart = (moyen[second] - moyen[meilleur]) / moyen[meilleur]
    print(f"\n==> Écrit par {noms[meilleur]} "
          f"(résidu {100 * ecart:.1f} % plus petit que pour {noms[second]}, "
          f"{100 * votesLig[meilleur]:.0f} % des lignes).")
    if ecart < 0.01:
        print("    Écart très faible : décision peu sûre.")

    if not args.sans_figure:
        H, Wimg = image.shape
        fig, ax = plt.subplots(figsize=(7, 7 * H / Wimg))
        ax.imshow(1 - image, cmap="gray")
        for (c, haut, bas), xs, pred in dessin:
            for x, p in zip(xs, pred):
                ax.add_patch(plt.Rectangle((x + LARGEUR // 2 - 4, bas - 6), 8, 6,
                                           color=COULEURS[p % len(COULEURS)], lw=0))
        ax.set_xticks([]); ax.set_yticks([])
        poignees = [plt.Rectangle((0, 0), 1, 1, color=COULEURS[i % len(COULEURS)]) for i in range(len(noms))]
        ax.legend(poignees, noms, loc="lower right", fontsize=7)
        ax.set_title(f"{cible.name} : écrit par {noms[meilleur]} ? (k = {args.k})", fontsize=9)
        sortie = FIG.parent / f"qui_a_ecrit_{cible.stem}.png"
        fig.tight_layout(); fig.savefig(sortie, dpi=150); plt.close(fig)
        print(f"\nFigure : {sortie}")


if __name__ == "__main__":
    main()
