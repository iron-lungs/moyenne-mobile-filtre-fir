# Théorie : transformée en Z et filtres à moyenne mobile

Ce document rassemble les résultats mathématiques utilisés dans le dépôt, avec leurs démonstrations. Il est écrit pour un étudiant de L2. Le cours [`notebooks/cours_moyenne_mobile.ipynb`](../notebooks/cours_moyenne_mobile.ipynb) en est la version « pratique », avec du code.

**Sommaire**

1. [Signaux numériques](#1-signaux-numériques)
2. [La transformée en Z](#2-la-transformée-en-z)
3. [Moyennes mobiles](#3-moyennes-mobiles)
4. [La moyenne mobile vue par la transformée en Z](#4-la-moyenne-mobile-vue-par-la-transformée-en-z)
5. [Bruit, biais et compromis biais-variance](#5-bruit-biais-et-compromis-biais-variance)
6. [Références](#6-références)

---

## 1. Signaux numériques

Un signal **analogique** $x(t)$ est une fonction d'une variable continue. Un ordinateur ne manipule que des suites de nombres. La **numérisation** se fait en deux étapes :

* l'**échantillonnage** : on relève $x$ aux instants $t_n = n T_s$, avec la période $T_s = 1/f_s$, ce qui donne la suite $x[n] = x(nT_s)$ ;
* la **quantification** : chaque valeur est arrondie sur $b$ bits, soit $2^b$ niveaux possibles. On la néglige dans ce projet.

**Théorème d'échantillonnage (Nyquist-Shannon).** Un signal dont le spectre ne contient aucune fréquence supérieure à $f_{\max}$ est entièrement déterminé par ses échantillons si

$$f_s > 2 f_{\max}.$$

Ici, $f_0 = 10$ Hz et $f_s = 2000$ Hz : la condition est très largement remplie, avec 200 points par période.

---

## 2. La transformée en Z

### 2.1 Définition

La **transformée en Z** (bilatérale) d'une suite $x[n]$ est la série de Laurent

$$X(z) = \mathcal{Z}\{x\}(z) = \sum_{n=-\infty}^{+\infty} x[n]\, z^{-n}, \qquad z \in \mathbb{C}.$$

La version **unilatérale** ne somme que sur $n \ge 0$. Les deux coïncident pour une suite **causale**, c'est-à-dire nulle pour $n < 0$.

### 2.2 Domaine de convergence

On sépare la partie causale et la partie anticausale :

$$X(z) = \underbrace{\sum_{n \ge 0} x[n] z^{-n}}_{X_2(z)} + \underbrace{\sum_{n \ge 1} x[-n] z^{n}}_{X_1(z)}.$$

Le **critère de Cauchy** (règle de la racine) donne :

* $X_2$ converge pour $|z| > R_-$, avec $R_- = \limsup_{n\to\infty} |x[n]|^{1/n}$, donc **à l'extérieur** d'un disque ;
* $X_1$ converge pour $|z| < R_+$, avec $R_+ = 1 / \limsup_{n\to\infty} |x[-n]|^{1/n}$, donc **à l'intérieur** d'un disque.

$X(z)$ converge donc dans la **couronne** $R_- < |z| < R_+$, qui peut être vide. Une suite causale (« droitière ») converge à l'extérieur d'un cercle. Une suite anticausale (« gauchère ») converge à l'intérieur.

**Suite finie.** Si $x[n] = 0$ en dehors de $0 \le n \le N-1$, alors $X(z) = \sum_{n=0}^{N-1} x[n] z^{-n}$ est un **polynôme en $z^{-1}$**. Elle converge partout sauf en $z = 0$.

### 2.3 Pôles et zéros

Quand $X(z)$ est une fraction rationnelle, ses **zéros** sont les valeurs où elle s'annule et ses **pôles** celles où elle diverge. Par exemple :

$$X(z) = 1 + 2z^{-1} + z^{-2} + 2z^{-3} + z^{-4} = \frac{z^4 + 2z^3 + z^2 + 2z + 1}{z^4}$$

a un pôle d'ordre 4 en $z = 0$ et quatre zéros. Le numérateur est palindromique. On divise par $z^2$ et on pose $u = z + 1/z$ :

$$u^2 + 2u - 1 = 0 \quad\Longrightarrow\quad u = -1 \pm \sqrt 2 .$$

* Pour $u = \sqrt2 - 1$ (on a $|u| < 2$), on obtient $z = e^{\pm i\theta}$ avec $\cos\theta = u/2$ : deux zéros **sur le cercle unité**, en $0{,}207 \pm 0{,}978\,i$.
* Pour $u = -1-\sqrt2$, on obtient deux zéros réels **inverses l'un de l'autre** : $-0{,}531$ et $-1{,}883$.

Ces valeurs sont vérifiées numériquement par `run_all` (figure 7).

### 2.4 Propriétés

Notons $x[n] \leftrightarrow X(z)$.

| Propriété | Signal | Transformée |
|---|---|---|
| Linéarité | $a x_1[n] + b x_2[n]$ | $a X_1(z) + b X_2(z)$ |
| **Retard** de $k$ échantillons | $x[n-k]$ | $z^{-k} X(z)$ |
| Multiplication par $n$ | $n\,x[n]$ | $-z\,\dfrac{dX}{dz}$ |
| Multiplication par $a^n$ | $a^n x[n]$ | $X(z/a)$ |
| **Convolution** | $(h * x)[n]$ | $H(z)\,X(z)$ |

**Retard (démonstration).** On pose $m = n-k$ :

$$\sum_n x[n-k] z^{-n} = \sum_m x[m] z^{-(m+k)} = z^{-k} X(z).$$

Le bloc électronique « retard d'un échantillon » (*unit delay*) correspond donc à une **multiplication par $z^{-1}$**.

**Convolution (démonstration).** Soit $y[n] = \sum_k h[n-k]\,x[k]$. On pose $m = n - k$ :

$$Y(z) = \sum_n \sum_k h[n-k]\,x[k]\, z^{-n} = \sum_k x[k] z^{-k} \sum_m h[m] z^{-m} = X(z)\,H(z).$$

> **Filtrer (convoluer) dans le domaine temporel, c'est multiplier dans le domaine Z.** Pour des suites finies, c'est littéralement le produit de deux polynômes, ce que font `conv` (MATLAB) et `np.convolve` (Python).

**Théorème de la valeur initiale.** Si $x$ est causale, $\displaystyle x[0] = \lim_{z \to \infty} X(z)$. En effet, $X(z) = x[0] + x[1]z^{-1} + \dots$

**Théorème de la valeur finale.** Si $x$ est causale et que $\lim_{n\to\infty} x[n]$ existe, alors $\displaystyle \lim_{n\to\infty} x[n] = \lim_{z \to 1} (z-1)X(z)$.

### 2.5 Transformée inverse

Pour un contour $C$ fermé, parcouru dans le sens direct et inclus dans la couronne de convergence :

$$x[n] = \frac{1}{2\pi i}\oint_C X(z)\, z^{n-1}\, dz .$$

**Démonstration.** On utilise $\frac{1}{2\pi i}\oint_C z^{l-1}\,dz = \delta_{l,0}$, puis on intervertit somme et intégrale (la convergence est uniforme sur $C$).

En pratique, on n'utilise que rarement cette formule. On préfère :

* l'**identification des coefficients**, pour une suite finie : $X(z) = 7 + 2z^{-1} - 9z^{-2}$ donne $x = [7, 2, -9]$ ;
* la **décomposition en éléments simples**, pour une fraction rationnelle ;
* le **théorème des résidus**.

### 2.6 Liens avec Fourier et Laplace

* **Fourier.** Sur le cercle unité, $z = e^{i\omega}$ avec $\omega = 2\pi f / f_s$, et $X(e^{i\omega}) = \sum_n x[n] e^{-i\omega n}$ est la **transformée de Fourier à temps discret**. La transformée en Z la généralise : elle peut exister même quand la série de Fourier diverge.
* **Laplace.** Pour un signal échantillonné, $\int x(t) e^{-st}\,dt$ devient $\sum_n x[n] e^{-snT_s}$. On retrouve la transformée en Z avec $z = e^{sT_s}$. Cette application envoie l'axe imaginaire du plan $s$ (stabilité marginale) sur le cercle unité, et le demi-plan gauche (systèmes stables) sur l'intérieur du disque unité.

---

## 3. Moyennes mobiles

### 3.1 Moyenne mobile simple (filtre FIR)

$$y[n] = \frac{1}{M}\sum_{k=0}^{M-1} x[n-k].$$

C'est la convolution de $x$ avec la **réponse impulsionnelle** $h[n] = 1/M$ pour $0 \le n \le M-1$, nulle ailleurs. Cette réponse est de durée finie, d'où le nom de filtre **FIR** (*Finite Impulse Response*). La version **centrée**, avec $M = 2K+1$, s'écrit :

$$y[n] = \frac{1}{M}\sum_{k=-K}^{K} x[n+k].$$

### 3.2 Moyenne mobile exponentielle (filtre IIR)

$$y[n] = \alpha\,x[n] + (1-\alpha)\,y[n-1] = \sum_{k\ge 0} \alpha (1-\alpha)^k x[n-k], \qquad 0 < \alpha \le 1 .$$

Tout le passé intervient, avec des poids qui décroissent exponentiellement. La réponse impulsionnelle est infinie : c'est un filtre **IIR**. Sa fonction de transfert

$$H(z) = \frac{\alpha}{1 - (1-\alpha) z^{-1}}$$

a un **pôle** en $z = 1 - \alpha$, intérieur au cercle unité, donc le filtre est stable. Son retard moyen vaut $(1-\alpha)/\alpha$ échantillons. En l'égalant au retard $(M-1)/2$ de la moyenne simple, on obtient la règle usuelle $\alpha = 2/(M+1)$.

---

## 4. La moyenne mobile vue par la transformée en Z

### 4.1 Fonction de transfert

Par linéarité et par la propriété de retard, $Y(z) = H(z) X(z)$ avec

$$H(z) = \frac{1}{M}\sum_{k=0}^{M-1} z^{-k} = \frac{1}{M}\,\frac{1 - z^{-M}}{1 - z^{-1}} = \frac{z^M - 1}{M\, z^{M-1}\,(z-1)} .$$

* **Zéros** : les racines $M$-ièmes de l'unité **sauf $z = 1$** (simplifié par le dénominateur), soit $z_k = e^{2i\pi k/M}$ pour $k = 1, \dots, M-1$. Ils sont tous sur le cercle unité.
* **Pôles** : $z = 0$, d'ordre $M - 1$. Il n'y en a aucun ailleurs, donc **un filtre FIR est toujours stable**.

### 4.2 Réponse en fréquence

On évalue $H$ sur le cercle unité, en $z = e^{i\omega}$ avec $\omega = 2\pi f/f_s$. On factorise $e^{-i\omega M/2}$ au numérateur et $e^{-i\omega/2}$ au dénominateur :

$$H(f) = \frac{1}{M}\,\frac{e^{-i\omega M/2}\,(e^{i\omega M/2} - e^{-i\omega M/2})}{e^{-i\omega/2}\,(e^{i\omega/2} - e^{-i\omega/2})} = \underbrace{\frac{\sin(\pi f M/f_s)}{M \sin(\pi f/f_s)}}_{G(f)}\; e^{-i\pi f (M-1)/f_s}.$$

* **Gain** $|G(f)|$ : il vaut 1 en $f = 0$ (une constante est conservée), puis décroît. Le filtre est un **passe-bas**. Il s'annule en $f_k = k f_s/M$, les fréquences des zéros. Entre les zéros, des **lobes secondaires** subsistent ; le premier culmine vers $-13$ dB (amplitude divisée par 4,5 environ). La moyenne mobile est un **mauvais séparateur de fréquences**, mais un **excellent réducteur de bruit blanc** à longueur donnée.
* **Phase** $-\pi f (M-1)/f_s$ : elle est **linéaire** en $f$, donc toutes les fréquences subissent le même retard $\tau = (M-1)/(2 f_s)$. Le signal est décalé sans être distordu par la phase. La version centrée multiplie par $e^{+i\pi f (M-1)/f_s}$ ; sa réponse $G(f)$ est réelle et le retard est nul.

**Cas particulier frappant.** Si la fenêtre couvre **exactement une période** ($M = f_s/f_0$), $f_0$ est un zéro de $H$ : la sinusoïde est **complètement effacée**. C'est logique, puisque la moyenne d'un sinus sur une période est nulle.

---

## 5. Bruit, biais et compromis biais-variance

### 5.1 Effet sur un bruit blanc

Si les $b[n]$ sont indépendants, de moyenne nulle et de variance $\sigma^2$, la sortie $\sum_k h[k] b[n-k]$ a pour variance $\sigma^2 \sum_k h[k]^2$. Pour la moyenne mobile :

$$\operatorname{Var}(y) = \sigma^2 \cdot M \cdot \frac{1}{M^2} = \frac{\sigma^2}{M}.$$

### 5.2 Erreur quadratique moyenne

On filtre $x = s + b$ avec $s[n] = A\sin(\omega_0 n)$. L'erreur $y - s$ est la somme de deux termes :

* le bruit filtré, de variance $\sigma^2/M$ ;
* la déformation déterministe du signal, $(H(f_0) - 1)\,s$, de puissance moyenne $\frac{A^2}{2}\lvert H(f_0)-1\rvert^2$.

Ces deux termes sont **non corrélés**, car le bruit est de moyenne nulle et indépendant du signal. Leurs puissances s'additionnent donc :

$$\boxed{\ \text{EQM}(M) = \underbrace{\frac{\sigma^2}{M}}_{\text{variance}} + \underbrace{\frac{A^2}{2}\,\big|H_{\text{mode}}(f_0) - 1\big|^2}_{\text{biais}}\ }$$

Dans cette formule, $H_{\text{mode}} = H$ en mode causal (le retard est une source majeure de biais) et $H_{\text{mode}} = G$ en mode centré. Le premier terme **décroît** avec $M$, le second **croît**. Il existe donc un $M$ optimal : c'est le **compromis biais-variance**, omniprésent en physique expérimentale et en statistique.

Sur les données du projet ($A = 1$, $\sigma^2 = 0{,}01$, $f_s/f_0 = 200$), cette formule prédit en mode centré $M_{\text{opt}} = 19$ et $\text{EQM}_{\min} = 6{,}3\cdot10^{-4}$. Les mesures donnent $M = 19$ en MATLAB et $M = 17$ en Python, deux tirages de bruit différents (figure 3).

### 5.3 Loi d'échelle

Pour $u = \pi f_0 / f_s \ll 1$ et $M \gg 1$, on développe $G = \frac{\sin(Mu)}{M\sin u} \approx 1 - \frac{(M^2-1)u^2}{6}$. On en déduit :

$$\text{EQM}_{\text{centré}}(M) \approx \frac{\sigma^2}{M} + \frac{A^2 u^4 M^4}{72}
\quad\Longrightarrow\quad
M_{\text{opt}} \approx \left(\frac{18\,\sigma^2}{A^2}\right)^{1/5}\left(\frac{f_s}{\pi f_0}\right)^{4/5}.$$

Application numérique : $M_{\text{opt}} \approx 19{,}7$. La dépendance en $\sigma^{2/5}$ est faible : il faut 32 fois plus de bruit pour doubler la fenêtre optimale.

---

## 6. Références

**Ouvrages**

* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3ᵉ éd., Pearson, 2010 : chapitres 2 à 5 (transformée en Z, systèmes LIT, filtres FIR).
* S. W. Smith, *The Scientist and Engineer's Guide to Digital Signal Processing*, 2ᵉ éd., 1999, chapitre 15 « Moving Average Filters ». Disponible gratuitement en ligne : <https://www.dspguide.com/ch15.htm>.

**Cours et notes en ligne**

* J. L. Crowley, *Traitement du signal : la transformée en Z*, 2000.
* G. Cormier, *Chapitre 8 : la transformée en Z*, Université de Moncton, 2013.
* M. Mignotte, *Transformée en Z*, cours IFT3205, Université de Montréal.

**Pages de référence**

* Wikipédia : [Transformée en Z](https://fr.wikipedia.org/wiki/Transform%C3%A9e_en_Z), [Moyenne mobile](https://fr.wikipedia.org/wiki/Moyenne_mobile), [Lissage exponentiel](https://fr.wikipedia.org/wiki/Lissage_exponentiel), [Fenêtrage](https://fr.wikipedia.org/wiki/Fen%C3%AAtrage).
* GaussianWaves, *Moving average filter (MA filter)* : <https://www.gaussianwaves.com/2010/11/moving-average-filter-ma-filter-2/>.
* Wireless Pi, *Moving Average Filter* : <https://wirelesspi.com/moving-average-filter/>.
* Documentation MathWorks : [`filter`](https://www.mathworks.com/help/matlab/ref/filter.html), [`ztrans`](https://www.mathworks.com/help/symbolic/ztrans.html), [`zplane`](https://www.mathworks.com/help/signal/ref/zplane.html).
* SciPy Cookbook, *FIR filter* : <https://scipy-cookbook.readthedocs.io/items/FIRFilter.html>.
