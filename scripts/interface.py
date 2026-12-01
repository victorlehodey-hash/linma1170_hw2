"""Appel de notre fonction svd (C) depuis Python, par ctypes.

Meme principe que TP_CSR/interface.py : on compile une bibliotheque
partagee (make -> libsvd.so ou libsvd.dylib) et on declare les types des
arguments. Les tableaux numpy complex128 en ordre Fortran (par colonnes)
ont exactement le stockage de double complex attendu par svd().
"""
import ctypes
import sys
from pathlib import Path

import numpy as np
import numpy.ctypeslib as npc

RACINE = Path(__file__).resolve().parent.parent
_EXT = {"darwin": "dylib", "win32": "dll"}.get(sys.platform, "so")   # bibliotheque de CE systeme
_lib = RACINE / f"libsvd.{_EXT}"
if not _lib.exists():
    raise FileNotFoundError(f"{_lib.name} introuvable : lancer `make` a la racine du projet")
LIB = ctypes.CDLL(str(_lib))

_cplx = npc.ndpointer(dtype=np.complex128, flags="F_CONTIGUOUS")
_cplx_ou_nul = ctypes.c_void_p     # U ou V peuvent valoir NULL
_reel = npc.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS")

LIB.svd.restype = ctypes.c_int
LIB.svd.argtypes = [
    ctypes.c_int, ctypes.c_int,     # m, n
    _cplx, ctypes.c_int,            # A, lda
    _reel,                          # s
    _cplx_ou_nul, ctypes.c_int,     # U, ldu
    _cplx_ou_nul, ctypes.c_int,     # V, ldv
]
LIB.lireStatsSVD.restype = None
LIB.lireStatsSVD.argtypes = [npc.ndpointer(dtype=np.float64, ndim=1),
                             npc.ndpointer(dtype=np.int32, ndim=1)]

CODES = {-1: "arguments invalides", 1: "pas de convergence", 2: "allocation"}


def _ptr(X):
    return None if X is None else X.ctypes.data_as(ctypes.c_void_p)


def svd(A, vecteurs=True, gauche=None, droite=None):
    """SVD reduite A = U diag(s) V^* par notre code C.

    Renvoie (U, s, V) si vecteurs=True, sinon s seul. V est renvoyee (pas V^*).
    gauche=False ou droite=False : U ou V ne sont pas calcules (None, cout reduit).
    """
    gauche = vecteurs if gauche is None else gauche
    droite = vecteurs if droite is None else droite
    A = np.asfortranarray(A, dtype=np.complex128)
    m, n = A.shape
    p = min(m, n)
    s = np.empty(p)
    U = np.empty((m, p), dtype=np.complex128, order="F") if gauche else None
    V = np.empty((n, p), dtype=np.complex128, order="F") if droite else None
    code = LIB.svd(m, n, A, m, s, _ptr(U), m, _ptr(V), n)
    if code != 0:
        raise RuntimeError(f"svd : echec ({CODES.get(code, code)})")
    if not (gauche or droite):
        return s
    return U, s, V


def stats():
    """Temps par etape (bidiag, reelle, QR, assemblage) et compteurs du dernier appel."""
    t = np.zeros(4)
    c = np.zeros(2, dtype=np.int32)
    LIB.lireStatsSVD(t, c)
    return {"bidiag": t[0], "reelle": t[1], "qr": t[2], "assemblage": t[3],
            "nbPas": int(c[0]), "nbDiagNulle": int(c[1])}


if __name__ == "__main__":
    rng = np.random.default_rng(1170)
    A = rng.standard_normal((6, 4)) + 1j * rng.standard_normal((6, 4))
    U, s, V = svd(A)
    print("s =", s)
    print("numpy =", np.linalg.svd(A, compute_uv=False))
    print("residu =", np.linalg.norm(A - U @ np.diag(s) @ V.conj().T) / np.linalg.norm(A))
    sys.exit(0)
