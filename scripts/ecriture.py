"""Pretraitement des pages manuscrites pour l'application (reconnaissance du scripteur).

Uniquement numpy et Pillow. Etapes :
  1. lirePage      : PDF de Genius Scan (une image JPEG par page) ou image -> niveaux de gris,
                     reechantillonnee a une echelle physique commune (DPI points par pouce) ;
  2. binariser     : fond normalise localement (eclairage), puis seuil d'Otsu (encre = 1) ;
     enleverGrille : efface les longues droites horizontales et verticales (feuille a carreaux
                     ou lignee, marge, soulignements) et rebouche les traits qu'elles coupaient ;
  3. normaliserTrait : squelette (amincissement de Zhang-Suen) puis epaississement a une
                     epaisseur fixe, pour que le classifieur ne reconnaisse pas le stylo ;
  4. lignesDeTexte : segmentation en lignes par profil horizontal ;
  5. fenetres      : fenetres glissantes 48 x 96 pixels (8 mm x 16 mm, 2 a 3 lettres) le long de
                     chaque ligne, reduites en 16 x 32 -> vecteurs de R^512 (colonnes de D_i).
"""
import re
from io import BytesIO
from pathlib import Path

import numpy as np
from PIL import Image

DPI = 150            # echelle commune : 1 pixel = 0,17 mm quelle que soit la resolution du scan
A4_POUCES = 8.27     # largeur A4, si l'on ne connait pas la taille physique (image seule)


# ---------------------------------------------------------------------------
# 1. Lecture
# ---------------------------------------------------------------------------
def lirePage(chemin, dpi=DPI):
    """Page en niveaux de gris dans [0, 1] (1 = blanc), a dpi points par pouce."""
    chemin = Path(chemin)
    if chemin.suffix.lower() == ".pdf":
        b = chemin.read_bytes()
        i = b.find(b"/DCTDecode")
        if i < 0:
            raise ValueError(f"{chemin.name} : pas d'image JPEG dans le PDF (scanner avec Genius Scan "
                             "ou fournir directement une image PNG/JPG)")
        debut = b.find(b"\xff\xd8", i)
        img = Image.open(BytesIO(b[debut:b.find(b"endstream", debut)]))
        mb = re.search(rb"/MediaBox\s*\[\s*[\d.\-]+\s+[\d.\-]+\s+([\d.]+)\s+([\d.]+)\s*\]", b)
        largeurPouces = float(mb.group(1)) / 72.0
    else:
        img = Image.open(chemin)
        largeurPouces = A4_POUCES
    img = img.convert("L")
    facteur = dpi * largeurPouces / img.width
    img = img.resize((round(img.width * facteur), round(img.height * facteur)), Image.LANCZOS)
    return np.asarray(img, dtype=float) / 255.0


# ---------------------------------------------------------------------------
# 2. Binarisation (Otsu) et nettoyage des bords
# ---------------------------------------------------------------------------
def _flouCarre(x, taille):
    """Moyenne locale carre par double moyenne glissante 1D (lignes puis colonnes)."""
    noyau = np.ones(taille) / taille
    lignes_lissees = np.apply_along_axis(lambda u: np.convolve(u, noyau, mode="same"), 1, x)
    return np.apply_along_axis(lambda u: np.convolve(u, noyau, mode="same"), 0, lignes_lissees)


def normaliserFond(gris, taille=61):
    """Divise chaque pixel par la luminosite locale du papier : un scan mal eclaire (fond gris,
    degrade d'ombre) devient un fond uniforme a 1. Deux passes : la seconde remplace l'encre
    (pixels nettement plus sombres que le fond) par le fond avant de lisser, pour que l'encre ne
    fonce pas l'estimation du papier."""
    fond = _flouCarre(gris, taille)
    sansEncre = np.where(gris < 0.85 * fond, fond, gris)
    fond = _flouCarre(sansEncre, taille)
    return np.clip(gris / np.maximum(fond, 1e-3), 0.0, 1.0)


def binariser(gris, marge=0.012):
    """Fond normalise localement, puis seuil d'Otsu (maximise la variance inter-classes de
    l'histogramme). Encre = True. Une fine bande au bord de la page (marge, en fraction) est
    effacee : ombres et traces du scanner."""
    g = normaliserFond(gris)
    h, _ = np.histogram(g, bins=256, range=(0, 1))
    p = h / h.sum()
    w = np.cumsum(p)
    mu = np.cumsum(p * np.arange(256))
    with np.errstate(divide="ignore", invalid="ignore"):
        var = (mu[-1] * w - mu) ** 2 / (w * (1 - w))
    seuil = (np.nanargmax(var) + 0.5) / 256
    encre = g < seuil
    H, W = encre.shape
    mh, mw = max(1, int(marge * H)), max(1, int(marge * W))
    encre[:mh, :] = encre[-mh:, :] = False
    encre[:, :mw] = encre[:, -mw:] = False
    return encre


# ---------------------------------------------------------------------------
# 2 bis. Suppression des lignes de la feuille (carreaux, lignes, marge)
# ---------------------------------------------------------------------------
def _longuesSuitesH(B, L, tolerance=1):
    """Pixels d'encre appartenant a une droite quasi horizontale d'au moins L pixels.

    Ouverture morphologique par un segment 1 x L, calculee par sommes cumulees : un pixel est
    garde s'il est couvert par une fenetre de L pixels consecutifs tous a l'encre. Pour tolerer
    une feuille legerement penchee (la droite descend d'un pixel tous les quelques centimetres),
    on epaissit d'abord B de tolerance pixels vers le haut et vers le bas."""
    H, W = B.shape
    if W < L:
        return np.zeros_like(B)
    E = B.copy()
    for t in range(1, tolerance + 1):
        E[t:] |= B[:-t]
        E[:-t] |= B[t:]
    c = np.zeros((H, W + 1), dtype=np.int32)
    np.cumsum(E, axis=1, out=c[:, 1:])
    plein = (c[:, L:] - c[:, :-L]) == L                  # fenetre [s, s+L) entierement a l'encre
    p = np.zeros((H, W - L + 2), dtype=np.int32)
    np.cumsum(plein, axis=1, out=p[:, 1:])
    j = np.arange(W)
    debut, fin = np.maximum(0, j - L + 1), np.minimum(j, W - L) + 1
    return ((p[:, fin] - p[:, debut]) > 0) & B           # couvert par une fenetre pleine


def _longueurSuitesH(B):
    """Pour chaque pixel d'encre, longueur de la suite horizontale d'encre qui le contient."""
    H, W = B.shape
    debuts = B.copy()
    debuts[:, 1:] &= ~B[:, :-1]                          # premier pixel de chaque suite
    ident = np.cumsum(debuts.ravel()).reshape(H, W)      # numero de suite (lignes separees)
    taille = np.bincount(ident[B], minlength=ident.max() + 1)
    return np.where(B, taille[ident], 0)


def enleverGrille(encre, longueur=120, epaisseur=4):
    """Efface les lignes d'une feuille a carreaux ou lignee (et marge, soulignements).

    1. Droites : suites quasi horizontales (ou verticales) d'au moins longueur pixels (2 cm a
       150 DPI, plus long que tout trait d'une lettre).
    2. Sur une droite horizontale, un pixel n'est efface que si l'encre y est mince dans le sens
       vertical (au plus epaisseur pixels, soit 0,7 mm) : c'est la ligne seule. Un trait
       d'ecriture qui la croise prolonge l'encre au-dessus ou au-dessous ; il est conserve. Idem
       pour les droites verticales. L'epaisseur est mesuree sans l'autre famille de droites, pour
       que les croisements de la grille soient effaces aussi."""
    dH = _longuesSuitesH(encre, longueur)
    dV = _longuesSuitesH(encre.T, longueur).T
    if not (dH.any() or dV.any()):
        return encre
    minceV = _longueurSuitesH((encre & ~dV).T).T <= epaisseur    # epaisseur verticale
    minceH = _longueurSuitesH(encre & ~dH) <= epaisseur          # epaisseur horizontale
    effacer = (dH & dV) | (dH & minceV) | (dV & minceH)
    return encre & ~effacer


# ---------------------------------------------------------------------------
# 3. Normalisation de l'epaisseur du trait
# ---------------------------------------------------------------------------
def _voisins(B):
    """Les 8 voisins P2..P9 (sens horaire depuis le nord) de chaque pixel, par decalages."""
    P = np.pad(B, 1)
    return [P[:-2, 1:-1], P[:-2, 2:], P[1:-1, 2:], P[2:, 2:],
            P[2:, 1:-1], P[2:, :-2], P[1:-1, :-2], P[:-2, :-2]]


def amincir(encre, iterMax=50):
    """Squelette par l'algorithme de Zhang-Suen (1984), vectorise avec numpy."""
    B = encre.astype(np.uint8)
    for _ in range(iterMax):
        change = False
        for passe in (0, 1):
            v = _voisins(B)
            nb = sum(v)                                            # nombre de voisins noirs
            cyc = v + [v[0]]
            trans = sum((cyc[k] == 0) & (cyc[k + 1] == 1) for k in range(8))   # transitions 0 -> 1
            p2, p4, p6, p8 = v[0], v[2], v[4], v[6]
            if passe == 0:
                c = (p2 * p4 * p6 == 0) & (p4 * p6 * p8 == 0)
            else:
                c = (p2 * p4 * p8 == 0) & (p2 * p6 * p8 == 0)
            a_effacer = (B == 1) & (nb >= 2) & (nb <= 6) & (trans == 1) & c
            if a_effacer.any():
                B[a_effacer] = 0
                change = True
        if not change:
            break
    return B.astype(bool)


def epaissir(B, rayon=1):
    """Dilatation par un carre (2 rayon + 1)^2, par decalages."""
    P = np.pad(B, rayon)
    H, W = B.shape
    R = np.zeros_like(B)
    for di in range(2 * rayon + 1):
        for dj in range(2 * rayon + 1):
            R |= P[di:di + H, dj:dj + W]
    return R


def normaliserTrait(encre, rayon=1):
    """Meme epaisseur de trait (2 rayon + 1 pixels) pour tous les stylos."""
    return epaissir(amincir(encre), rayon)


# ---------------------------------------------------------------------------
# 4. Lignes de texte
# ---------------------------------------------------------------------------
def _lisser(x, largeur):
    largeur = max(1, int(largeur) | 1)                      # impair
    return np.convolve(x, np.ones(largeur) / largeur, mode="same")


def interligne(encre, lagMin=20, lagMax=200):
    """Interligne (en pixels) : premier maximum de l'autocorrelation du profil horizontal."""
    prof = _lisser(encre.sum(axis=1).astype(float), 5)
    prof -= prof.mean()
    ac = np.correlate(prof, prof, mode="full")[len(prof) - 1:]
    ac /= ac[0]
    lags = np.arange(lagMin, min(lagMax, len(ac) - 1))
    # premier maximum local significatif
    for L in lags:
        if ac[L] > ac[L - 1] and ac[L] >= ac[L + 1] and ac[L] > 0.1:
            return int(L)
    return int(lags[np.argmax(ac[lags])])


def lignesDeTexte(encre, hauteurRelMin=0.15):
    """Lignes de texte : (centre, haut, bas) pour chaque ligne.

    Les jambages de lignes voisines se touchent souvent : un simple seuil sur le profil
    horizontal fusionne alors plusieurs lignes. On estime l'interligne T par autocorrelation,
    on lisse le profil sur T/2 et l'on garde ses maxima locaux distants d'au moins 0,6 T
    (un par ligne : le centre du corps de l'ecriture). Les frontieres sont les minima du
    profil entre deux centres."""
    T = interligne(encre)
    prof = encre.sum(axis=1).astype(float)
    lisse = _lisser(prof, T // 2)
    pics = [i for i in range(1, len(lisse) - 1)
            if lisse[i] >= lisse[i - 1] and lisse[i] > lisse[i + 1]]
    pics.sort(key=lambda i: -lisse[i])
    gardes = []
    for i in pics:                                   # du plus haut au plus bas
        if all(abs(i - j) >= 0.6 * T for j in gardes):
            gardes.append(i)
    if not gardes:
        return []
    ref = np.median([lisse[i] for i in gardes])
    centres = sorted(i for i in gardes if lisse[i] >= hauteurRelMin * ref)
    lignes = []
    for k, c in enumerate(centres):
        haut = max(0, c - T // 2) if k == 0 else int(np.argmin(lisse[centres[k - 1]:c]) + centres[k - 1])
        bas = min(len(prof), c + T // 2) if k == len(centres) - 1 else int(np.argmin(lisse[c:centres[k + 1]]) + c)
        lignes.append((c, haut, bas))
    return lignes


# ---------------------------------------------------------------------------
# 5. Fenetres glissantes
# ---------------------------------------------------------------------------
def fenetres(image, ligne, hauteur=48, largeur=96, pas=8, encreMin=0.04, reduction=3):
    """Fenetres hauteur x largeur centrees verticalement sur le centre de la ligne (corps de
    l'ecriture), decalees de pas pixels ; on garde celles qui contiennent assez d'encre.

    Tout ce qui sort de la bande [haut, bas) de la ligne est efface : sinon une fenetre de test
    contiendrait des morceaux des lignes voisines, qui sont dans l'ensemble d'apprentissage.
    Chaque fenetre est reduite d'un facteur reduction (moyenne par blocs, anti-repliement) puis
    deroulee en vecteur (par colonnes). Renvoie une matrice (hauteur*largeur/reduction^2) x N et
    l'abscisse de chaque fenetre."""
    yc, haut, bas = ligne
    y0 = yc - hauteur // 2
    H, Wimg = image.shape
    strip = np.zeros((hauteur, Wimg))
    for r in range(hauteur):
        y = y0 + r
        if max(haut, 0) <= y < min(bas, H):
            strip[r] = image[y]
    dim = (hauteur // reduction) * (largeur // reduction)
    colonnes = np.nonzero(strip.sum(axis=0))[0]
    if colonnes.size == 0:
        return np.zeros((dim, 0)), np.zeros(0)
    vecteurs, xs = [], []
    for x in range(colonnes[0], colonnes[-1] - largeur + 2, pas):
        bande = image[max(haut, 0):min(bas, H), x:x + largeur]
        poids_y = bande.sum(axis=1)
        if poids_y.sum() < encreMin * hauteur * largeur:
            continue
        # Barycentre vertical local de l'encre (insensible a l'inclinaison de la feuille)
        yc_local = max(haut, 0) + int(round(np.average(np.arange(len(poids_y)), weights=poids_y)))
        f = np.zeros((hauteur, largeur))
        for r in range(hauteur):
            y = yc_local - hauteur // 2 + r
            if max(haut, 0) <= y < min(bas, H):
                f[r] = image[y, x:x + largeur]
        if not f.any():
            # barycentre entre deux amas d'encre eloignes (ligne haute) : fenetre vide, sans
            # direction (norme nulle) -> ignoree
            continue
        f = f.reshape(hauteur // reduction, reduction, largeur // reduction, reduction).mean(axis=(1, 3))
        vecteurs.append(f.ravel(order="F"))
        xs.append(x)
    if not vecteurs:
        return np.zeros((dim, 0)), np.zeros(0)
    return np.array(vecteurs).T, np.array(xs)


EXTENSIONS = (".pdf", ".png", ".jpg", ".jpeg")


def pagesApprentissage(dossier):
    """Pages d'apprentissage triees : [(chemin, prenom, session)].

    Chaque sous-dossier represente une personne ; le nom du fichier n'influence
    pas son attribution. Le suffixe _commun indique la session commune.
    """
    pages = []
    for p in sorted(Path(dossier).iterdir()):
        if p.name.startswith("."):
            continue
        if not p.is_dir():
            if p.is_file() and p.suffix.lower() in EXTENSIONS:
                print(f"  (ignore : {p.name} -- placer la page dans un sous-dossier par personne)")
            continue
        prenom = p.name
        for fichier in sorted(p.iterdir()):
            if (fichier.is_file() and not fichier.name.startswith(".")
                    and fichier.suffix.lower() in EXTENSIONS):
                session = "commun" if fichier.stem.lower().endswith("_commun") else "libre"
                pages.append((fichier, prenom, session))
    return pages


def pretraiter(chemin, normaliser=True):
    """Page -> (image binaire utilisee, liste des lignes (centre, haut, bas))."""
    encre = enleverGrille(binariser(lirePage(chemin)))
    image = normaliserTrait(encre) if normaliser else encre
    return image, lignesDeTexte(encre)
