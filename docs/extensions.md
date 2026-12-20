# Pour aller plus loin : cinq extensions

Les extensions sont classées de la plus simple à la plus ambitieuse. Pour chacune, on donne l'idée physique, ce qu'il faut changer dans le code et ce que l'on apprend.

---

## 1. La moyenne mobile exponentielle *(facile)*

**Idée physique.** Au lieu d'oublier brutalement les points sortis de la fenêtre, on les oublie **progressivement** :

$$y[n] = \alpha\,x[n] + (1-\alpha)\,y[n-1].$$

C'est exactement la réponse d'un **circuit RC** échantillonné, avec $\alpha \approx T_s / (RC)$ quand $T_s \ll RC$. C'est aussi la mémoire d'un thermomètre qui se met lentement à la température ambiante.

**Changement de code.**

* Ajouter une fonction `moyenne_exponentielle(x, alpha)` en MATLAB et en Python. Une boucle de trois lignes suffit, ou bien `filter(alpha, [1, alpha-1], x)` / `lfilter`.
* Ajouter une courbe « EQM en fonction de $\alpha$ » sur la figure 3.
* Dans le plan z, tracer le pôle en $z = 1 - \alpha$.

**Ce qu'on apprend.**

* La différence entre filtres **FIR** (des zéros seulement) et **IIR** (un pôle apparaît).
* La notion de **stabilité** : que se passe-t-il si $\alpha > 2$ ?
* Une phase **non linéaire** : les fréquences ne sont plus toutes retardées du même temps.

## 2. Des fenêtres pondérées : triangulaire, Hann, gaussienne *(facile à moyen)*

**Idée physique.** La fenêtre rectangulaire coupe brutalement, d'où les lobes secondaires à $-13$ dB. Une fenêtre qui descend doucement vers 0 aux bords réduit ces lobes. La fenêtre triangulaire correspond à une moyenne mobile appliquée **deux fois**, $H(z)^2$ : les lobes descendent à $-26$ dB.

**Changement de code.**

* Généraliser `moyenne_mobile` en `filtre_fir(x, h)`, où `h` est une réponse impulsionnelle quelconque normalisée ($\sum h = 1$).
* Comparer les gains (figure 4) et les EQM (figure 3) de plusieurs fenêtres.

**Ce qu'on apprend.**

* Le compromis entre largeur du lobe principal (résolution) et hauteur des lobes secondaires (fuite spectrale). C'est le même compromis qu'en analyse spectrale (FFT) et qu'en optique (apodisation d'une pupille).
* La variance du bruit filtré vaut $\sigma^2 \sum h^2$. À longueur égale, la fenêtre rectangulaire la minimise : c'est un bon exercice d'inégalité de Cauchy-Schwarz.

## 3. Lisser sans écraser les pics : le filtre de Savitzky-Golay *(moyen)*

**Idée physique.** En spectroscopie, une raie fine est **aplatie** par la moyenne mobile, ce qui fausse sa hauteur et sa largeur. Le filtre de Savitzky-Golay ajuste un **polynôme** (de degré 2 ou 4) sur chaque fenêtre par moindres carrés, au lieu d'une constante. On montre que cela reste un filtre FIR, avec des coefficients particuliers.

**Changement de code.**

* Calculer les coefficients par moindres carrés, en quelques lignes avec `pinv` ou `np.linalg.lstsq`. On peut vérifier contre `sgolay` (MATLAB, Signal Processing Toolbox) ou `scipy.signal.savgol_filter`.
* Nouveau signal test : une gaussienne étroite plus du bruit.
* Mesurer la hauteur et la largeur à mi-hauteur du pic après filtrage.

**Ce qu'on apprend.**

* Le lien entre ajustement par moindres carrés et convolution.
* Le fait que le « meilleur » filtre dépend de ce qu'on veut **préserver** (une amplitude, une position, une largeur).

## 4. Des données réelles et un bruit non blanc *(moyen)*

**Idée physique.** Les vrais bruits sont rarement blancs : ils sont souvent en $1/f$, ou contiennent une dérive lente ou le secteur à 50 Hz. On peut enregistrer un signal réel avec l'application **phyphox**, par exemple l'accéléromètre d'un téléphone posé sur une machine à laver, ou un pendule.

**Changement de code.**

* Ajouter un dossier `data/` et une fonction de lecture CSV.
* Sans vérité connue, il faut une autre stratégie pour choisir $M$ : analyser le spectre des **résidus** $x - y$ (ils devraient ressembler à un bruit blanc), ou faire une validation croisée (prédire un point à partir des autres).
* Pour une ligne à 50 Hz : choisir $M$ pour que $50$ Hz tombe sur un **zéro** de $H$, c'est-à-dire $M = k\,f_s / 50$.

**Ce qu'on apprend.**

* La densité spectrale de puissance du bruit.
* La différence entre une simulation propre et une expérience réelle.
* L'utilisation **délibérée** des zéros du filtre pour éliminer une fréquence parasite connue.

## 5. Le filtre optimal de Wiener, puis le filtre de Kalman *(ambitieux)*

**Idée physique.** La moyenne mobile n'est qu'un choix parmi d'autres. Si l'on connaît les spectres du signal et du bruit, le **filtre de Wiener** est le filtre linéaire qui **minimise exactement l'EQM** :

$$H_{\text{opt}}(f) = \frac{S_s(f)}{S_s(f) + S_b(f)}.$$

Pour un signal qui évolue selon une loi physique connue, comme un mobile soumis à des forces, le **filtre de Kalman** en est la version récursive, en temps réel. Il est utilisé pour le GPS, le guidage des fusées et la fusion de capteurs.

**Changement de code.**

* Implémenter le filtre de Wiener dans le domaine fréquentiel (FFT, multiplication, FFT inverse).
* Comparer son EQM à celle de la meilleure moyenne mobile (figure 3) : de combien gagne-t-on ?
* Pour Kalman : modéliser un oscillateur harmonique bruité et estimer sa position et sa vitesse.

**Ce qu'on apprend.**

* La notion de **filtre optimal** et le rôle de l'information a priori sur le signal.
* Les liens avec l'inférence bayésienne.
* Pourquoi, sans connaissance a priori, la simple moyenne mobile reste un choix robuste et très utilisé.
