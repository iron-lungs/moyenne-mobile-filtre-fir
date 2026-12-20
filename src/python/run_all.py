"""Reproduit TOUS les résultats du projet (figures + tableau d'erreurs).

Depuis la racine du dépôt :

    python src/python/run_all.py            # enregistre les figures
    python src/python/run_all.py --afficher # ... et les affiche à l'écran

Sorties (dans results/python/) :
    fig1_signaux.png                 signal propre et signal bruité
    fig2_lissage.png                 moyenne mobile causale vs centrée
    fig3_eqm.png                     erreur en fonction de M (biais-variance)
    fig4_reponse_frequentielle.png   gain |H(f)| en décibels
    fig5_poles_zeros.png             zéros de H(z) sur le cercle unité
    fig6_filter.png                  notre filtre vs une convolution tronquée (filter / lfilter)
    fig7_transformee_z.png           exemple de transformée en Z
    eqm.csv                          valeurs numériques de la figure 3

Équivalent MATLAB : src/matlab/run_all.m
"""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

from moyenne_mobile import (
    Parametres,
    eqm,
    eqm_theorique,
    generer_signaux,
    moyenne_mobile,
    reponse_frequentielle,
    texte_transformee_z,
)

RACINE = Path(__file__).resolve().parents[2]
DOSSIER = RACINE / "results" / "python"

BLEU, ORANGE, VERT = "#0072BD", "#D95319", "#77AC30"
COULEURS = (BLEU, ORANGE, VERT)
GRIS = "#C8C8C8"


def enregistrer(fig, nom):
    fig.tight_layout()
    fig.savefig(DOSSIER / nom, dpi=130, bbox_inches="tight")   # "tight" : rien n'est coupé


# ---------------------------------------------------------------------------
def figure_signaux(plt, t, s, x, s2, x2, p):
    """Figure 1 : à quoi ressemble la mesure ?"""
    fig, (a, b) = plt.subplots(2, 1, figsize=(9, 6))
    a.plot(t, x, color="#8CB3F2", lw=0.8, label="mesure bruitée x = s + b")
    a.plot(t, s, "r", lw=1.5, label="signal utile s")
    a.set_title(f"(a) Sinusoïde $f_0$ = {p.f0:g} Hz + bruit blanc ($\\sigma^2$ = {p.sigma2:g})")
    b.plot(t, x2, color="#8CB3F2", lw=0.8, label="mesure bruitée")
    b.plot(t, s2, "r", lw=1.5, label="signal utile")
    b.set_title(f"(b) Signal composé : sin(2π {p.f0:g} t) + cos(2π {2 * p.f0:g} t) + bruit")
    b.set_xlabel("temps t (s)")
    for ax in (a, b):
        ax.set_xlim(0, 0.2)
        ax.set_ylabel("amplitude")
        ax.grid(alpha=0.4)
        ax.legend(loc="upper right")
    enregistrer(fig, "fig1_signaux.png")


# ---------------------------------------------------------------------------
def figure_lissage(plt, t, s, x, s2, x2, p):
    """Figure 2 : effet de M, causal (retard) vs centré (pas de retard)."""
    fig, axes = plt.subplots(3, 1, figsize=(9, 8.5))
    titres = {
        "causal": "(a) Moyenne mobile CAUSALE : le signal lissé est en retard",
        "centre": "(b) Moyenne mobile CENTRÉE : aucun retard, mais atténuation si M est grand",
    }
    for ax, mode in zip(axes[:2], ("causal", "centre")):
        ax.plot(t, x, color=GRIS, lw=0.8, label="mesure bruitée")
        ax.plot(t, s, "k--", lw=1.2, label="signal utile")
        for M, c in zip(p.M_exemples, COULEURS):
            ax.plot(t, moyenne_mobile(x, M, mode), color=c, lw=1.4, label=f"M = {M}")
        ax.set_ylim(-1.5, 1.5)
        ax.set_title(titres[mode])

    # (c) Signal composé : pour M = 41, gain 0,93 à 10 Hz mais 0,75 à 20 Hz
    M = 41
    ax = axes[2]
    ax.plot(t, x2, color=GRIS, lw=0.8, label="mesure bruitée")
    ax.plot(t, s2, "k--", lw=1.2, label="signal utile")
    ax.plot(t, moyenne_mobile(x2, M, "centre"), color=ORANGE, lw=1.4, label=f"centrée, M = {M}")
    ax.set_ylim(-2.2, 2.2)
    ax.set_title("(c) Signal composé : chaque fréquence est atténuée différemment")
    ax.set_xlabel("temps t (s)")
    for ax in axes:
        ax.set_xlim(0, 0.2)
        ax.set_ylabel("amplitude")
        ax.grid(alpha=0.4)
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))
    enregistrer(fig, "fig2_lissage.png")


# ---------------------------------------------------------------------------
def figure_eqm(plt, s, x, p):
    """Figure 3 : erreur quadratique moyenne en fonction de M (mesure vs théorie)."""
    Ms = p.M_balayage
    e_causal = np.array([eqm(moyenne_mobile(x, M, "causal"), s) for M in Ms])
    e_centre = np.array([eqm(moyenne_mobile(x, M, "centre"), s) for M in Ms])
    th_causal = eqm_theorique(Ms, p, "causal")
    th_centre = eqm_theorique(Ms, p, "centre")

    i_opt = int(np.argmin(e_centre))
    M_opt, e_opt = int(Ms[i_opt]), float(e_centre[i_opt])
    M_th = int(Ms[np.argmin(th_centre)])

    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.semilogy(Ms, e_causal, "o", color=ORANGE, ms=4, mfc="none", label="causale : mesure")
    ax.semilogy(Ms, th_causal, "-", color=ORANGE, lw=1.3, label="causale : théorie")
    ax.semilogy(Ms, e_centre, "s", color=BLEU, ms=4, mfc="none", label="centrée : mesure")
    ax.semilogy(Ms, th_centre, "-", color=BLEU, lw=1.3, label="centrée : théorie")
    ax.axhline(p.sigma2, color="k", ls=":", lw=1.2, label="sans filtre ($\\sigma^2$)")
    ax.plot(M_opt, e_opt, "*", color="gold", mec="k", ms=16,
            label=f"optimum mesuré : M = {M_opt} (théorie : {M_th})")
    ax.set_xlim(0, Ms[-1] + 1)
    ax.set_xlabel("longueur de la fenêtre M (échantillons)")
    ax.set_ylabel("erreur quadratique moyenne")
    ax.set_title("Compromis biais-variance : il existe une longueur de fenêtre optimale")
    ax.grid(which="both", alpha=0.3)
    ax.legend(loc="lower right")
    enregistrer(fig, "fig3_eqm.png")

    tableau = np.column_stack([Ms, e_causal, th_causal, e_centre, th_centre])
    np.savetxt(DOSSIER / "eqm.csv", tableau, delimiter=",", fmt=["%d"] + ["%.6e"] * 4,
               header="M,eqm_causal_mesure,eqm_causal_theorie,eqm_centre_mesure,eqm_centre_theorie",
               comments="")
    return M_opt, e_opt


# ---------------------------------------------------------------------------
def figure_reponse_frequentielle(plt, p):
    """Figure 4 : gain du filtre en fonction de la fréquence."""
    f = np.linspace(0, 500, 5001)
    fig, ax = plt.subplots(figsize=(9, 5))
    for M, c in zip(p.M_exemples, COULEURS):
        G = np.abs(reponse_frequentielle(M, f, p.fs))
        ax.plot(f, 20 * np.log10(np.maximum(G, 1e-6)), color=c, lw=1.3, label=f"M = {M}")
    ax.axvline(p.f0, color="k", ls="--", lw=1, label=f"$f_0$ = {p.f0:g} Hz")
    ax.axvline(2 * p.f0, color="k", ls=":", lw=1, label=f"2 $f_0$ = {2 * p.f0:g} Hz")
    ax.set_ylim(-60, 5)
    ax.set_xlim(0, 500)
    ax.set_xlabel("fréquence f (Hz)")
    ax.set_ylabel("gain 20 log$_{10}$|H(f)|  (dB)")
    ax.set_title("Réponse en fréquence : passe-bas, zéros en f = k $f_s$/M, "
                 f"lobes secondaires vers -13 dB  ($f_s$ = {p.fs:g} Hz)", fontsize=10)
    ax.grid(alpha=0.4)
    ax.legend(loc="upper right")
    enregistrer(fig, "fig4_reponse_frequentielle.png")


# ---------------------------------------------------------------------------
def figure_poles_zeros(plt, p):
    """Figure 5 : H(z) = (z^(M-1) + ... + z + 1) / (M z^(M-1))."""
    M = p.M_pz
    zeros_H = np.roots(np.ones(M))
    theta = np.linspace(0, 2 * np.pi, 400)
    fig, ax = plt.subplots(figsize=(6, 6.5))
    ax.plot(np.cos(theta), np.sin(theta), "k:", lw=1, label="cercle unité |z| = 1")
    ax.plot(zeros_H.real, zeros_H.imag, "o", mfc="none", mec=BLEU, ms=11, mew=1.5,
            label=f"{M - 1} zéros : $z = e^{{2i\\pi k/{M}}}$, k = 1..{M - 1}")
    ax.plot(0, 0, "x", color=ORANGE, ms=12, mew=2, label=f"pôle d'ordre {M - 1} en z = 0")
    ax.plot(1, 0, "*", color=VERT, ms=13, label="z = 1 (fréquence nulle) : pas de zéro")
    ax.text(0.06, -0.12, str(M - 1), color=ORANGE, fontweight="bold")
    ax.set_aspect("equal")
    ax.set_xlim(-1.4, 1.4)
    ax.set_ylim(-1.4, 1.4)
    ax.set_xlabel("partie réelle de z")
    ax.set_ylabel("partie imaginaire de z")
    ax.set_title(f"Pôles et zéros de la moyenne mobile, M = {M}")
    ax.grid(alpha=0.4)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1)
    enregistrer(fig, "fig5_poles_zeros.png")


# ---------------------------------------------------------------------------
def figure_filter(plt, p):
    """Figure 6 : moyenne_mobile = convolution tronquée (filter MATLAB / scipy lfilter).

    filter(B, 1, x) de MATLAB et scipy.signal.lfilter(B, 1, x) calculent
    np.convolve(x, B)[:len(x)] : ils supposent x[n] = 0 avant le début.
    """
    L = p.M_pz
    rng = np.random.default_rng(p.graine)
    x = 100 * rng.random(100)                       # signal aléatoire uniforme sur [0, 100]
    y_filter = np.convolve(x, np.ones(L) / L)[:x.size]
    y_nous = moyenne_mobile(x, L, "causal")
    n = np.arange(x.size)

    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.axvspan(0, L - 1.5, color="#FFE6CC", label=f"régime transitoire (n < {L - 1})")
    ax.plot(n, x, ".-", color="#BFBFBF", lw=0.8, label="signal aléatoire x[n]")
    ax.plot(n, y_filter, "o", mfc="none", mec=ORANGE, ms=6, label=f"filter(ones({L})/{L}, 1, x)")
    ax.plot(n, y_nous, ".-", color=BLEU, lw=1.3, label=f"moyenne_mobile(x, {L})")
    ax.set_xlim(0, x.size)
    ax.set_ylim(0, 100)
    ax.set_xlabel("indice de l'échantillon n")
    ax.set_ylabel("amplitude")
    ax.set_title(f"filter() suppose x[n] = 0 avant le début : ses {L - 1} premières sorties "
                 "sont tirées vers 0. Ensuite, les deux coïncident.", fontsize=10)
    ax.grid(alpha=0.4)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=4, fontsize=8)
    enregistrer(fig, "fig6_filter.png")
    ecart = np.max(np.abs(y_nous[L - 1:] - y_filter[L - 1:]))
    print(f"Écart max. moyenne_mobile / filter (après transitoire) : {ecart:.1e}")


# ---------------------------------------------------------------------------
def figure_transformee_z(plt, p):
    """Figure 7 : transformée en Z d'une suite finie, et Y(z) = H(z) X(z)."""
    x = np.array(p.x_tz, dtype=float)
    h = np.array([1, 1]) / 2                         # moyenne mobile sur M = 2
    y = np.convolve(x, h)                            # convolution = produit de polynômes

    print(texte_transformee_z(x, "X"))
    print(texte_transformee_z(h, "H"))
    print(texte_transformee_z(y, "Y"))

    zeros_X = np.roots(x)                            # zéros de (z^4 + 2z^3 + z^2 + 2z + 1) / z^4
    theta = np.linspace(0, 2 * np.pi, 400)

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(10, 3.8))
    a.stem(np.arange(x.size), x, basefmt=" ")
    a.set_title("(a) x[n] = [1 2 1 2 1]")
    b.stem(np.arange(y.size), y, linefmt=ORANGE, markerfmt="o", basefmt=" ")
    b.set_title("(b) y = x * h,  h = [1/2 1/2]")
    for ax in (a, b):
        ax.set_xlim(-0.5, 5.5)
        ax.set_ylim(0, 2.5)
        ax.set_xlabel("n")
        ax.grid(alpha=0.4)
    c.plot(np.cos(theta), np.sin(theta), "k:", lw=1)
    c.plot(zeros_X.real, zeros_X.imag, "o", mfc="none", mec=BLEU, ms=9, mew=1.5)
    c.plot(0, 0, "x", color=ORANGE, ms=11, mew=2)
    c.text(0.08, -0.22, "4", color=ORANGE, fontweight="bold")
    c.set_aspect("equal")
    c.set_xlim(-2.1, 1.3)
    c.set_ylim(-1.4, 1.4)
    c.set_xlabel("Re z")
    c.set_ylabel("Im z")
    c.set_title("(c) zéros (o) et pôles (x) de X(z)")
    c.grid(alpha=0.4)
    enregistrer(fig, "fig7_transformee_z.png")


# ---------------------------------------------------------------------------
def main(afficher: bool = False):
    if not afficher:
        matplotlib.use("Agg")                        # pas de fenêtre : mode « batch »
    import matplotlib.pyplot as plt

    DOSSIER.mkdir(parents=True, exist_ok=True)

    p = Parametres()
    t, s, b = generer_signaux(p)
    x = s + b                                        # mesure = signal utile + bruit

    # Signal composé : fondamental à f0 + harmonique à 2 f0, sur le MÊME axe de temps
    s2 = p.A * np.sin(2 * np.pi * p.f0 * t) + p.A * np.cos(2 * np.pi * 2 * p.f0 * t)
    x2 = s2 + b

    print("=== Moyenne mobile et filtre FIR : reproduction des résultats ===")
    print(f"fs = {p.fs:g} Hz, f0 = {p.f0:g} Hz, {t.size} échantillons, "
          f"variance du bruit = {p.sigma2:g}")
    print(f"Variance mesurée du bruit : {np.var(b, ddof=1):.5f} (attendu {p.sigma2:.5f})")

    figure_signaux(plt, t, s, x, s2, x2, p)
    figure_lissage(plt, t, s, x, s2, x2, p)
    M_opt, e_opt = figure_eqm(plt, s, x, p)
    figure_reponse_frequentielle(plt, p)
    figure_poles_zeros(plt, p)
    figure_filter(plt, p)
    figure_transformee_z(plt, p)

    print(f"EQM sans filtre            : {eqm(x, s):.2e}")
    print(f"Meilleur M (mode centré)   : M = {M_opt}, EQM = {e_opt:.2e}")
    print(f"Figures enregistrées dans  : {DOSSIER}")

    if afficher:
        plt.show()


if __name__ == "__main__":
    parseur = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parseur.add_argument("--afficher", action="store_true", help="afficher les figures à l'écran")
    main(parseur.parse_args().afficher)
