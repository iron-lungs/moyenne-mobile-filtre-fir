"""Tests qui vérifient la PHYSIQUE du filtre, pas seulement le code.

Lancer depuis la racine du dépôt :

    pytest

Chaque test correspond à une propriété démontrable à la main (voir
docs/theorie.md). Ce sont les mêmes tests que tests/matlab/test_moyenne_mobile.m.
"""

import numpy as np
import pytest
from scipy.signal import lfilter

from moyenne_mobile import (
    Parametres,
    eqm,
    eqm_theorique,
    generer_signaux,
    moyenne_mobile,
    reponse_frequentielle,
    texte_transformee_z,
)


# --- 1. Définition -------------------------------------------------------------
def test_definition_directe():
    """y[n] = moyenne des M derniers échantillons, calculée avec une simple boucle."""
    x = np.random.default_rng(1).standard_normal(50)
    M = 7
    y = moyenne_mobile(x, M, "causal")
    y_boucle = np.full(50, np.nan)
    for n in range(M - 1, 50):
        y_boucle[n] = x[n - M + 1:n + 1].mean()
    np.testing.assert_allclose(y, y_boucle, atol=1e-12)


def test_identique_a_lfilter():
    """Après le régime transitoire, notre filtre = scipy.signal.lfilter (= filter de MATLAB)."""
    x = np.random.default_rng(2).random(100)
    M = 9
    y = moyenne_mobile(x, M)
    y_ref = lfilter(np.ones(M) / M, [1.0], x)
    np.testing.assert_allclose(y[M - 1:], y_ref[M - 1:], atol=1e-12)


# --- 2. Cas limites physiques ----------------------------------------------------
def test_M_egal_1_ne_change_rien():
    x = np.random.default_rng(3).standard_normal(30)
    np.testing.assert_allclose(moyenne_mobile(x, 1), x, atol=1e-15)


def test_constante_conservee():
    """Gain à fréquence nulle H(z=1) = 1 : une constante traverse le filtre intacte."""
    y = moyenne_mobile(np.full(40, 3.7), 11, "centre")
    np.testing.assert_allclose(y[~np.isnan(y)], 3.7, atol=1e-12)


def test_rampe_centree_exacte_et_retard_causal():
    """Une droite est conservée par la moyenne centrée ; la causale la retarde de (M-1)/2."""
    n = np.arange(60)
    x = 2 * n + 5
    M = 9
    yc = moyenne_mobile(x, M, "centre")
    ok = ~np.isnan(yc)
    np.testing.assert_allclose(yc[ok], x[ok], atol=1e-10)
    ya = moyenne_mobile(x, M, "causal")
    ok = ~np.isnan(ya)
    np.testing.assert_allclose(ya[ok], 2 * (n[ok] - (M - 1) / 2) + 5, atol=1e-10)


def test_frequence_annulee():
    """Une sinusoïde de période exactement M échantillons est totalement supprimée."""
    M = 20
    n = np.arange(200)
    y = moyenne_mobile(np.sin(2 * np.pi * n / M + 0.3), M)
    assert np.max(np.abs(y[~np.isnan(y)])) < 1e-12


def test_attenuation_sinus():
    """Amplitude de sortie (centrée) = G(f) = sin(pi f M/fs) / (M sin(pi f/fs))."""
    fs, f, M = 2000, 10, 41
    t = np.arange(4000) / fs
    y = moyenne_mobile(np.sin(2 * np.pi * f * t), M, "centre")
    G = np.sin(np.pi * f * M / fs) / (M * np.sin(np.pi * f / fs))
    assert np.nanmax(y) == pytest.approx(G, rel=1e-4)


def test_erreurs_de_parametres():
    with pytest.raises(ValueError):
        moyenne_mobile(np.ones(10), 4, "centre")      # M pair en mode centré
    with pytest.raises(ValueError):
        moyenne_mobile(np.ones(10), 11)               # fenêtre plus longue que le signal


# --- 3. Domaine fréquentiel et transformée en Z -----------------------------------
def test_reponse_frequentielle_forme_fermee():
    fs, M = 2000, 13
    f = np.linspace(1, 999, 500)
    H = reponse_frequentielle(M, f, fs)
    G = np.abs(np.sin(np.pi * f * M / fs) / (M * np.sin(np.pi * f / fs)))
    np.testing.assert_allclose(np.abs(H), G, atol=1e-12)
    # phase linéaire : H exp(+i pi f (M-1)/fs) est réel
    assert np.max(np.abs((H * np.exp(1j * np.pi * f * (M - 1) / fs)).imag)) < 1e-12
    assert reponse_frequentielle(M, 0.0, fs) == pytest.approx(1.0)


def test_zeros_sur_cercle_unite():
    """Les zéros de H(z) sont les racines M-ièmes de l'unité, sauf z = 1."""
    M = 9
    z = np.roots(np.ones(M))
    np.testing.assert_allclose(np.abs(z), 1, atol=1e-10)
    attendus = np.exp(2j * np.pi * np.arange(1, M) / M)
    np.testing.assert_allclose(np.sort(np.angle(z)), np.sort(np.angle(attendus)), atol=1e-8)


def test_convolution_egale_produit_de_polynomes():
    """Y(z) = H(z) X(z) : multiplier les polynômes en z^-1 = convoluer les suites."""
    x = np.array([1, 2, 1, 2, 1], dtype=float)
    h = np.array([1, 1]) / 2
    y = np.convolve(x, h)
    np.testing.assert_allclose(y, [0.5, 1.5, 1.5, 1.5, 1.5, 0.5], atol=1e-15)
    z0 = 0.7 + 0.4j                                   # un point quelconque du plan complexe
    X = np.sum(x * z0 ** -np.arange(x.size))
    H = np.sum(h * z0 ** -np.arange(h.size))
    Y = np.sum(y * z0 ** -np.arange(y.size))
    assert Y == pytest.approx(X * H, abs=1e-12)


# --- 4. Statistique du bruit et compromis biais-variance ---------------------------
def test_variance_du_bruit_divisee_par_M():
    sigma2, M = 0.01, 25
    b = np.sqrt(sigma2) * np.random.default_rng(3).standard_normal(200_000)
    y = moyenne_mobile(b, M)
    assert np.var(y[~np.isnan(y)]) == pytest.approx(sigma2 / M, rel=0.03)


@pytest.mark.parametrize("mode", ["causal", "centre"])
@pytest.mark.parametrize("M", [5, 21, 61])
def test_eqm_mesuree_proche_theorie(M, mode):
    p = Parametres()
    _, s, b = generer_signaux(p)
    e = eqm(moyenne_mobile(s + b, M, mode), s)
    assert e == pytest.approx(eqm_theorique(M, p, mode), rel=0.25)


def test_optimum_biais_variance():
    """La théorie prédit un minimum d'erreur strictement à l'intérieur du balayage."""
    p = Parametres()
    e = eqm_theorique(p.M_balayage, p, "centre")
    i = int(np.argmin(e))
    assert 0 < i < len(p.M_balayage) - 1
    assert e.min() < p.sigma2                         # filtrer aide vraiment


def test_texte_transformee_z():
    assert texte_transformee_z([1, 2, 1, 2, 1], "X") == "X(z) = 1 + 2 z^-1 + 1 z^-2 + 2 z^-3 + 1 z^-4"
