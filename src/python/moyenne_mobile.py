"""Moyenne mobile et filtre FIR : fonctions de calcul.

Ce module est l'équivalent Python des fichiers de ``src/matlab/`` :

=========================  =================================
Python                     MATLAB
=========================  =================================
``Parametres``             ``parametres.m``
``generer_signaux``        ``generer_signaux.m``
``moyenne_mobile``         ``moyenne_mobile.m``
``reponse_frequentielle``  ``reponse_frequentielle.m``
``eqm``                    ``eqm.m``
``eqm_theorique``          ``eqm_theorique.m``
``texte_transformee_z``    ``texte_transformee_z.m``
=========================  =================================

Il ne contient que des calculs : aucun affichage. Les figures sont
produites par ``run_all.py``.
"""

from dataclasses import dataclass, field

import numpy as np


# ---------------------------------------------------------------------------
# Paramètres
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Parametres:
    """Tous les paramètres physiques et numériques du projet, au même endroit."""

    # Signal utile : s(t) = A sin(2 pi f0 t)
    A: float = 1.0            # amplitude                              [u.a.]
    f0: float = 10.0          # fréquence du signal                    [Hz]
    Ns: int = 200             # échantillons par période               [-]
    duree: float = 1.0        # durée du signal (10 périodes)          [s]

    # Bruit blanc gaussien b ~ N(0, sigma2)
    sigma2: float = 1e-2      # variance du bruit (écart-type 0,1)     [u.a.^2]
    graine: int = 2019        # graine aléatoire -> résultats reproductibles

    # Filtres étudiés
    M_exemples: tuple = (5, 21, 61)                          # pour les figures
    M_balayage: np.ndarray = field(default_factory=lambda: np.arange(1, 252, 2))
    M_pz: int = 9                                            # pôles-zéros

    # Exemple de transformée en Z calculée « à la main »
    x_tz: tuple = (1, 2, 1, 2, 1)

    @property
    def fs(self) -> float:
        """Fréquence d'échantillonnage f_s = f0 * Ns = 2000 Hz."""
        return self.f0 * self.Ns


# ---------------------------------------------------------------------------
# Signaux
# ---------------------------------------------------------------------------
def generer_signaux(p: Parametres):
    """Renvoie (t, s, b) : instants [s], signal utile, bruit blanc gaussien.

    La graine rend le tirage reproductible d'une exécution à l'autre.
    MATLAB utilise un autre générateur : les bruits diffèrent entre les deux
    langages, mais leurs propriétés statistiques sont identiques.
    """
    rng = np.random.default_rng(p.graine)
    n_points = int(round(p.duree * p.fs)) + 1        # 2001 points, comme 0:1/fs:duree
    t = np.arange(n_points) / p.fs
    s = p.A * np.sin(2 * np.pi * p.f0 * t)
    b = np.sqrt(p.sigma2) * rng.standard_normal(n_points)
    return t, s, b


# ---------------------------------------------------------------------------
# Le filtre
# ---------------------------------------------------------------------------
def moyenne_mobile(x, M: int, mode: str = "causal"):
    """Filtre à moyenne mobile (filtre FIR à fenêtre rectangulaire).

    mode="causal" : y[n] = (1/M) * somme_{k=0}^{M-1} x[n-k]
                    (n'utilise que le passé, comme un appareil en temps réel)
    mode="centre" : y[n] = (1/M) * somme_{k=-K}^{K} x[n+k], K = (M-1)/2
                    (utilise passé et futur ; M doit être impair)

    Renvoie un tableau de même taille que x. Aux bords, là où la fenêtre
    sortirait du signal, y vaut NaN : on n'invente pas de valeurs.

    Idée clé : une moyenne mobile est une CONVOLUTION du signal avec la
    réponse impulsionnelle h = [1/M, ..., 1/M]. np.convolve(..., "valid")
    ne garde que les positions où la fenêtre est pleine.
    """
    x = np.asarray(x, dtype=float)
    if int(M) != M or M < 1:
        raise ValueError("M doit être un entier >= 1.")
    M = int(M)
    if M > x.size:
        raise ValueError(f"La fenêtre (M = {M}) est plus longue que le signal ({x.size} points).")

    h = np.ones(M) / M                               # réponse impulsionnelle
    moyennes = np.convolve(x, h, mode="valid")       # une valeur par fenêtre complète
    y = np.full(x.size, np.nan)

    if mode == "causal":
        # La fenêtre x[n-M+1 .. n] est complète à partir de n = M-1 (indices Python).
        y[M - 1:] = moyennes
    elif mode == "centre":
        if M % 2 == 0:
            raise ValueError("En mode centré, M doit être impair.")
        K = (M - 1) // 2
        y[K:x.size - K] = moyennes
    else:
        raise ValueError("mode inconnu : utilisez 'causal' ou 'centre'.")
    return y


def reponse_frequentielle(M: int, f, fs: float):
    """Réponse en fréquence H(f) de la moyenne mobile causale (nombres complexes).

    C'est H(z) = (1/M) * somme_{k=0}^{M-1} z^-k évaluée sur le cercle unité,
    en z = exp(2i pi f / fs). On la calcule à partir de cette définition ;
    les tests vérifient la forme fermée
        |H(f)| = |sin(pi f M / fs) / (M sin(pi f / fs))|,  phase = -pi f (M-1) / fs.
    """
    f = np.asarray(f, dtype=float)
    k = np.arange(M).reshape(-1, 1)                  # colonne : indices de la fenêtre
    w = 2 * np.pi * f.reshape(1, -1) / fs            # ligne : pulsations réduites
    H = np.exp(-1j * k * w).mean(axis=0)             # (1/M) * somme sur k
    return H.reshape(f.shape)


# ---------------------------------------------------------------------------
# Erreur quadratique moyenne
# ---------------------------------------------------------------------------
def eqm(y, reference) -> float:
    """Moyenne de (y - reference)^2 en ignorant les NaN (bords du filtre).

    La référence doit être le signal PROPRE : on mesure à quel point le filtre
    retrouve la vérité, pas à quel point il ressemble à la mesure bruitée.
    """
    y = np.asarray(y)
    ok = ~np.isnan(y)
    return float(np.mean((y[ok] - np.asarray(reference)[ok]) ** 2))


def eqm_theorique(M, p: Parametres, mode: str):
    """Erreur quadratique moyenne prédite par la théorie.

        EQM(M) = sigma2 / M                   <- bruit résiduel (VARIANCE)
               + (A^2 / 2) |Hm(f0) - 1|^2      <- déformation du signal (BIAIS)

    mode="causal" : Hm = H, retard de (M-1)/2 échantillons compris
    mode="centre" : Hm = H exp(+i pi f0 (M-1)/fs), retard retiré
    """
    M_tab = np.atleast_1d(M)
    e = np.empty(M_tab.size)
    for j, Mj in enumerate(M_tab):
        H = reponse_frequentielle(int(Mj), p.f0, p.fs)
        if mode == "centre":
            H = H * np.exp(1j * np.pi * p.f0 * (Mj - 1) / p.fs)
        e[j] = p.sigma2 / Mj + p.A ** 2 / 2 * abs(H - 1) ** 2
    return e if np.ndim(M) else float(e[0])


# ---------------------------------------------------------------------------
# Transformée en Z d'une suite finie
# ---------------------------------------------------------------------------
def texte_transformee_z(c, nom: str) -> str:
    """Écrit X(z) = somme_n x[n] z^-n pour une suite finie.

    >>> texte_transformee_z([1, 2, 1, 2, 1], "X")
    'X(z) = 1 + 2 z^-1 + 1 z^-2 + 2 z^-3 + 1 z^-4'
    """
    termes = []
    for n, v in enumerate(c):
        v = f"{v:g}"
        termes.append(v if n == 0 else f"{v} z^-{n}")
    return f"{nom}(z) = " + " + ".join(termes)
