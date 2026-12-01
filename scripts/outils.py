"""Outils communs : generateurs de matrices de test et mesures de la section 4."""
import numpy as np

EPS = np.finfo(float).eps


def gaussienne(rng, m, n, complexe=True):
    A = rng.standard_normal((m, n))
    if complexe:
        A = A + 1j * rng.standard_normal((m, n))
    return A


def unitaireAleatoire(rng, n, complexe=True):
    """Facteur Q d'une matrice gaussienne (enonce, section 4).
    On fixe la phase des r_kk pour que Q soit bien distribuee."""
    Q, R = np.linalg.qr(gaussienne(rng, n, n, complexe))
    d = np.diag(R)
    return Q * (d / np.abs(d))


def prescrite(rng, m, n, sigma, complexe=True):
    """A = Q1 diag(sigma) Q2^*, valeurs singulieres connues par construction."""
    p = min(m, n)
    Q1 = unitaireAleatoire(rng, m, complexe)[:, :p]
    Q2 = unitaireAleatoire(rng, n, complexe)[:, :p]
    return (Q1 * sigma) @ Q2.conj().T, Q1, Q2


def geometrique(p, kappa):
    """sigma_k en progression geometrique de 1 a 1/kappa."""
    return kappa ** (-np.arange(p) / max(p - 1, 1))


def mesures(A, U, s, V, sRef=None):
    """Les quatre quantites de la section 4 de l'enonce.
    Pour A = 0, le residu relatif n'a pas de sens : on renvoie le residu absolu."""
    p = len(s)
    nA = np.linalg.norm(A)
    R = np.linalg.norm(A - (U * s) @ V.conj().T)
    res = R / nA if nA > 0 else R
    eU = np.linalg.norm(U.conj().T @ U - np.eye(p))
    eV = np.linalg.norm(V.conj().T @ V - np.eye(p))
    eS = np.nan
    if sRef is not None:
        eS = np.max(np.abs(s - sRef)) / max(sRef[0], np.finfo(float).tiny)
    return res, eU, eV, eS
