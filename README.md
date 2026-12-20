# Moyenne mobile et filtre FIR : lisser un signal bruité

*De la moyenne de quelques points à la transformée en Z : un projet pédagogique en MATLAB et en Python.*

🇬🇧 [English version](README.en.md)

![Compromis biais-variance](results/matlab/fig3_eqm.png)

---

## Sommaire

1. [But du projet](#but-du-projet)
2. [L'intuition physique](#lintuition-physique)
3. [Les mathématiques en bref](#les-mathématiques-en-bref)
4. [La méthode numérique](#la-méthode-numérique)
5. [Organisation du dépôt](#organisation-du-dépôt)
6. [Installation](#installation)
7. [Reproduire les résultats pas à pas](#reproduire-les-résultats-pas-à-pas)
8. [Figures attendues](#figures-attendues)
9. [Pour aller plus loin](#pour-aller-plus-loin)
10. [Références](#références)
11. [Licence](#licence)

---

## But du projet

Toute mesure est bruitée. Le moyen le plus simple d'y voir plus clair est de **faire la moyenne des points voisins** : c'est la **moyenne mobile**. Ce dépôt montre que ce geste banal est un véritable **filtre numérique**, et répond à quatre questions :

1. **De combien** la moyenne mobile réduit-elle le bruit ?
2. **Quel prix** paie-t-on en échange (retard, déformation du signal) ?
3. **Quelle taille de fenêtre** faut-il choisir ? *Réponse : il existe un optimum, et on sait le calculer.*
4. **Que dit la transformée en Z** de ce filtre ? *Réponse : c'est un simple polynôme, dont les zéros sur le cercle unité expliquent tout son comportement.*

**Public visé :** étudiants de L2 en physique, en mathématiques ou en ingénierie, et toute personne curieuse. Il suffit de connaître les sommes géométriques, les nombres complexes ($e^{i\theta}$) et la notion de variance.

**Par où commencer ?** Par le cours guidé [`notebooks/cours_moyenne_mobile.ipynb`](notebooks/cours_moyenne_mobile.ipynb), qui se lit directement sur GitHub. Ensuite, [`docs/theorie.md`](docs/theorie.md) rassemble toutes les démonstrations.

---

## L'intuition physique

Imaginez un thermomètre dont l'affichage tremble de ±0,1 °C. Pour lire la vraie température, vous faites naturellement la moyenne des dernières valeurs. Trois effets apparaissent alors :

* **Le bruit diminue.** En moyennant $M$ valeurs indépendantes, les fluctuations se compensent : leur variance est divisée par $M$.
* **Le signal est en retard.** La moyenne des $M$ dernières valeurs décrit ce qui se passait *au milieu* de la fenêtre, c'est-à-dire il y a $(M-1)/2$ échantillons.
* **Le signal est déformé.** Si la température varie vite, la moyenne « arrondit » les extrêmes. Une fenêtre aussi longue qu'une période d'oscillation efface même complètement l'oscillation.

Une petite fenêtre laisse passer le bruit ; une grande fenêtre déforme le signal. Entre les deux se trouve un **optimum** : c'est le **compromis biais-variance**, que l'on retrouve partout en physique expérimentale.

---

## Les mathématiques en bref

**Le modèle.** Un signal sinusoïdal échantillonné à la fréquence $f_s$, auquel s'ajoute un bruit blanc gaussien de variance $\sigma^2$ :

$$x[n] = A\sin\left(2\pi f_0 \frac{n}{f_s}\right) + b[n].$$

**Le filtre.** La moyenne mobile causale de longueur $M$ est une convolution :

$$y[n] = \frac{1}{M}\sum_{k=0}^{M-1} x[n-k].$$

**Sa transformée en Z.** Un retard d'un échantillon correspond à une multiplication par $z^{-1}$. Le filtre devient donc un polynôme :

$$H(z) = \frac{Y(z)}{X(z)} = \frac{1}{M}\sum_{k=0}^{M-1} z^{-k} = \frac{1}{M}\,\frac{1 - z^{-M}}{1 - z^{-1}}.$$

Ses zéros $z_k = e^{2i\pi k/M}$ ($k = 1, \dots, M-1$) sont sur le cercle unité ; son seul pôle est $z = 0$. Le filtre est donc toujours stable.

**Sa réponse en fréquence.** Sur le cercle unité, $z = e^{2i\pi f/f_s}$ :

$$H(f) = \underbrace{\frac{\sin(\pi f M/f_s)}{M\sin(\pi f/f_s)}}_{\text{gain : passe-bas}}\ \underbrace{e^{-i\pi f(M-1)/f_s}}_{\text{retard de } (M-1)/2}.$$

**Le compromis biais-variance.** L'erreur quadratique moyenne par rapport au signal propre vaut

$$\text{EQM}(M) = \underbrace{\frac{\sigma^2}{M}}_{\text{bruit résiduel}} + \underbrace{\frac{A^2}{2}\big|H(f_0) - 1\big|^2}_{\text{déformation du signal}}.$$

Pour une fenêtre centrée, cela conduit à la loi d'échelle

$$M_{\text{opt}} \approx \left(\frac{18\,\sigma^2}{A^2}\right)^{1/5}\left(\frac{f_s}{\pi f_0}\right)^{4/5}.$$

Toutes les démonstrations se trouvent dans [`docs/theorie.md`](docs/theorie.md).

---

## La méthode numérique

| Choix | Pourquoi |
|---|---|
| Moyenne mobile calculée comme une **convolution** (`conv` / `np.convolve`, option `valid`) | C'est la définition même du filtre FIR ; c'est exact (pas d'approximation) et rapide. |
| Deux versions : **causale** (passé seulement) et **centrée** (passé + futur, $M$ impair) | Pour séparer l'effet du retard de celui de l'atténuation. |
| Bords marqués `NaN` | On n'invente pas de valeurs là où la fenêtre est incomplète. |
| Erreur mesurée contre le **signal propre** | C'est la seule mesure honnête de la qualité du filtre (voir [pièges classiques](docs/erreurs_classiques.md)). |
| Chaque résultat numérique est comparé à une **formule théorique** | Les tests vérifient la physique, pas seulement le code. |
| Graine aléatoire fixée, paramètres réunis en un seul endroit | Les résultats sont reproductibles. |
| **Aucune toolbox MATLAB** nécessaire | Accessible à tous ; compatible avec MATLAB R2017a et plus récent. |

**Paramètres par défaut** (fichiers `parametres.m` et `Parametres`) : $A = 1$, $f_0 = 10$ Hz, 200 échantillons par période ($f_s = 2000$ Hz), durée de 1 s, $\sigma^2 = 0{,}01$, graine 2019.

---

## Organisation du dépôt

```
.
├── README.md / README.en.md      ce fichier (français / anglais)
├── LICENSE                       licence MIT
├── requirements.txt              dépendances Python (versions figées)
├── pytest.ini                    configuration des tests Python
├── src/
│   ├── matlab/                   code MATLAB (une fonction par fichier)
│   │   ├── parametres.m              tous les paramètres
│   │   ├── generer_signaux.m         signal + bruit
│   │   ├── moyenne_mobile.m          le filtre (causal ou centré)
│   │   ├── reponse_frequentielle.m   H(f)
│   │   ├── eqm.m / eqm_theorique.m   erreur mesurée / prédite
│   │   ├── texte_transformee_z.m     écrit X(z) d'une suite finie
│   │   ├── fr.m                      affichage des accents (MATLAB < R2020a)
│   │   └── run_all.m                 ▶ reproduit toutes les figures
│   └── python/                   même chose en Python
│       ├── moyenne_mobile.py         toutes les fonctions de calcul
│       └── run_all.py                ▶ reproduit toutes les figures
├── notebooks/
│   ├── cours_moyenne_mobile.ipynb    ▶ le cours guidé (Python)
│   └── cours_moyenne_mobile.m        le même cours en MATLAB
├── tests/
│   ├── matlab/test_moyenne_mobile.m  14 tests de physique
│   └── python/test_moyenne_mobile.py 20 tests de physique
├── results/
│   ├── matlab/                   figures + eqm.csv produits par MATLAB
│   └── python/                   figures + eqm.csv produits par Python
└── docs/
    ├── theorie.md                transformée en Z, filtres, démonstrations
    ├── erreurs_classiques.md     11 pièges fréquents et comment les éviter
    └── extensions.md             5 pistes pour aller plus loin
```

---

## Installation

### MATLAB

Il suffit de MATLAB **R2017a ou plus récent**, sans toolbox. Clonez le dépôt :

```bash
git clone https://github.com/iron-lungs/moyenne-mobile-filtre-fir.git
```

### Python

Python **3.10 ou plus récent** (testé avec 3.12) :

```bash
git clone https://github.com/iron-lungs/moyenne-mobile-filtre-fir.git
cd moyenne-mobile-filtre-fir
python -m venv .venv
# Windows :      .venv\Scripts\activate
# macOS/Linux :  source .venv/bin/activate
pip install -r requirements.txt
```

---

## Reproduire les résultats pas à pas

### En MATLAB

```matlab
cd src/matlab
run_all                         % calcule, affiche et enregistre les 7 figures dans results/matlab/
cd ../..
runtests('tests/matlab')        % 14 tests, tous doivent passer
```

Pour suivre le cours : ouvrez `notebooks/cours_moyenne_mobile.m` depuis le dossier `notebooks/` et exécutez-le section par section (`Ctrl + Entrée`).

### En Python

```bash
python src/python/run_all.py    # enregistre les 7 figures dans results/python/ (--afficher pour les voir)
pytest                          # 20 tests, tous doivent passer
jupyter notebook notebooks/cours_moyenne_mobile.ipynb
```

### Résultats numériques attendus

`run_all` affiche notamment :

| Grandeur | Théorie | MATLAB | Python |
|---|---|---|---|
| EQM sans filtre ($\approx \sigma^2$) | $1{,}0\cdot10^{-2}$ | $9{,}8\cdot10^{-3}$ | $9{,}6\cdot10^{-3}$ |
| $M$ optimal, moyenne **centrée** | 19 | 19 | 17 |
| EQM minimale, moyenne centrée | $6{,}3\cdot10^{-4}$ | $6{,}0\cdot10^{-4}$ | $5{,}3\cdot10^{-4}$ |
| $M$ optimal, moyenne **causale** | 3 | 3 | 3 |

MATLAB et Python n'utilisent pas le même générateur aléatoire. Le bruit tiré est donc différent, et les valeurs mesurées varient légèrement autour de la théorie. C'est normal : c'est la nature statistique du problème. Les valeurs complètes sont dans `results/*/eqm.csv`.

---

## Figures attendues

Les figures ci-dessous ont été produites par `run_all.m`. La version Python produit les mêmes figures dans `results/python/`.

**Figure 1. Le problème.** Une sinusoïde à 10 Hz (en haut) et un signal composé de deux fréquences (en bas), noyés dans un bruit blanc.

![Signaux](results/matlab/fig1_signaux.png)

**Figure 2. Le lissage et ses deux prix.** (a) La moyenne causale est **en retard**, d'autant plus que $M$ est grand. (b) La moyenne centrée supprime le retard mais **atténue** le signal quand $M$ est grand. (c) Sur un signal composé, l'harmonique à 20 Hz est plus atténuée que le fondamental à 10 Hz : le filtre déforme la forme d'onde.

![Lissage](results/matlab/fig2_lissage.png)

**Figure 3. Le compromis biais-variance** (figure du haut de page). Les points sont mesurés, les traits sont donnés par la formule théorique, sans aucun ajustement. La moyenne centrée atteint son minimum pour $M \approx 19$, où l'erreur est divisée par 16 environ. La moyenne causale est vite dominée par son retard.

**Figure 4. La réponse en fréquence.** C'est un passe-bas, avec des zéros en $f = k f_s / M$ et des lobes secondaires qui remontent vers $-13$ dB.

![Réponse en fréquence](results/matlab/fig4_reponse_frequentielle.png)

**Figure 5. Le plan z** pour $M = 9$ : 8 zéros régulièrement espacés sur le cercle unité (il manque $z = 1$, la fréquence nulle) et un pôle d'ordre 8 à l'origine.

![Pôles et zéros](results/matlab/fig5_poles_zeros.png)

**Figure 6. Comparaison avec `filter()`.** Notre implémentation coïncide exactement avec `filter` de MATLAB (et `lfilter` de SciPy), sauf pendant le régime transitoire, où `filter` suppose que le signal valait 0 avant son début.

![filter](results/matlab/fig6_filter.png)

**Figure 7. La transformée en Z à la main.** La suite $x = [1, 2, 1, 2, 1]$ filtrée par $h = [\tfrac12, \tfrac12]$ donne $y = x * h$. Dans le plan z, cela correspond à $Y(z) = H(z)X(z)$, un simple produit de polynômes. En (c), les zéros de $X(z)$ : deux sur le cercle unité et deux réels inverses l'un de l'autre.

![Transformée en Z](results/matlab/fig7_transformee_z.png)

---

## Pour aller plus loin

Le détail de chaque piste se trouve dans [`docs/extensions.md`](docs/extensions.md) :

1. **Moyenne mobile exponentielle** : l'équivalent numérique d'un circuit RC. Un pôle apparaît, et l'on passe d'un filtre FIR à un filtre IIR.
2. **Fenêtres pondérées** (triangulaire, Hann, gaussienne) : moins de lobes secondaires, mais un lobe principal plus large.
3. **Filtre de Savitzky-Golay** : lisser une raie spectrale sans écraser son pic.
4. **Données réelles** (accéléromètre d'un smartphone) et bruit non blanc : choisir $M$ sans connaître la vérité, et supprimer le 50 Hz du secteur grâce aux zéros du filtre.
5. **Filtres de Wiener et de Kalman** : le filtre linéaire *optimal*, et sa version en temps réel.

Les erreurs les plus fréquentes quand on code ce genre de projet sont recensées dans [`docs/erreurs_classiques.md`](docs/erreurs_classiques.md).

---

## Références

* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3ᵉ éd., Pearson, 2010.
* S. W. Smith, *The Scientist and Engineer's Guide to Digital Signal Processing*, chapitre 15, « Moving Average Filters » : <https://www.dspguide.com/ch15.htm>.
* G. Cormier, *Chapitre 8 : la transformée en Z*, Université de Moncton, 2013.
* J. L. Crowley, *Traitement du signal : la transformée en Z*, 2000.
* Wikipédia : [Transformée en Z](https://fr.wikipedia.org/wiki/Transform%C3%A9e_en_Z), [Moyenne mobile](https://fr.wikipedia.org/wiki/Moyenne_mobile).

La liste complète se trouve dans [`docs/theorie.md`](docs/theorie.md#6-références).

---

## Licence

Le code et les documents sont distribués sous **licence MIT** (voir [`LICENSE`](LICENSE)). Vous pouvez les réutiliser, les modifier et les diffuser librement, y compris en cours, à condition de conserver la mention de copyright.

Auteur : **iron-lungs**.
