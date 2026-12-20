# Pièges classiques (et comment ce code les évite)

Ce projet est né d'un travail d'étudiant. Sa première version contenait plusieurs des erreurs ci-dessous. Elles sont **très fréquentes** : beaucoup d'entre elles ne provoquent aucun message d'erreur et produisent des figures d'apparence plausible. C'est précisément ce qui les rend dangereuses.

Chaque piège est classé selon sa gravité :

* 🔴 **critique** : le résultat physique est faux ;
* 🟠 **important** : le résultat est biaisé ou la méthode est incorrecte ;
* 🟢 **mineur** : lisibilité ou reproductibilité.

---

## 🔴 1. Additionner des signaux échantillonnés sur des axes de temps différents

```matlab
t  = 0 : 1/2000 : 0.2;     % 401 points
t1 = 0 : 1/4000 : 0.1;     % 401 points aussi... mais t1 = t/2 !
x  = sin(2*pi*10*t) + cos(2*pi*20*t1);
```

Les deux vecteurs ont la même longueur, donc MATLAB les additionne sans broncher. Mais `cos(2*pi*20*t1)`, tracé sur l'axe `t`, vaut `cos(2*pi*10*t)` : le « cosinus à 20 Hz » est en réalité **à 10 Hz**. Le « signal quelconque » devient alors une simple sinusoïde, $\sin + \cos = \sqrt2\,\sin(\cdot + \pi/4)$.

✅ **Règle :** un seul axe de temps par expérience. Toutes les composantes sont calculées sur ce même `t` (voir `run_all`, signal composé).

## 🔴 2. Mesurer l'erreur par rapport à la mesure bruitée

```matlab
EQM = mean((y - x_bruite).^2);   % faux
```

Un filtre parfait, qui retrouverait exactement le signal propre, aurait une « erreur » égale à la variance du bruit. On ne mesure alors pas la qualité du filtre.

✅ **Règle :** en simulation, on connaît la vérité ; on compare au **signal propre** (`eqm(y, s)`). Sur des données réelles, sans vérité connue, il faut d'autres méthodes (validation croisée, analyse des résidus).

## 🔴 3. Mal compenser le retard du filtre causal

La moyenne causale retarde le signal de $(M-1)/2$ échantillons (voir [théorie, §4.2](theorie.md#42-réponse-en-fréquence)). Comparer `y(n)` à `s(n)` sans compensation, ou avec un mauvais décalage (par exemple $M-1$), produit une erreur dominée par le **déphasage**, et non par le bruit.

Un mauvais décalage peut même faire **décroître** artificiellement l'erreur quand $M$ augmente, parce que le retard réel se rapproche du décalage appliqué. La courbe semble alors confirmer « plus $M$ est grand, mieux c'est », pour une raison qui n'a rien à voir avec le filtrage.

✅ **Règle :** soit on utilise une moyenne **centrée** (`moyenne_mobile(x, M, 'centre')`), soit on compare la moyenne causale **telle quelle**, et on reconnaît que le retard fait partie de l'erreur. La figure 3 montre les deux.

## 🟠 4. Croire que « plus la fenêtre est grande, meilleur est le lissage »

C'est faux dès que le signal varie : il y a un **compromis biais-variance** (figure 3). Avec nos paramètres, l'optimum est $M \approx 19$. À $M = 200$, soit exactement une période, la sinusoïde est **entièrement effacée**.

✅ **Règle :** toujours tracer l'erreur en fonction du paramètre de lissage et chercher le minimum, puis le comparer à la théorie (`eqm_theorique`).

## 🟠 5. Laisser un indice figé dans une boucle

```matlab
for k = 1:length(N_filtre)
    N_k = N_filtre(end);      % devrait être N_filtre(k)
    ...
```

Toutes les itérations utilisent alors la même valeur. Le code tourne, la courbe a une forme crédible, mais elle ne mesure pas ce qu'on croit.

✅ **Règle :** un test automatique sur un cas connu (par exemple « l'erreur mesurée ≈ l'erreur théorique », dans `tests/`) détecte ce genre d'erreur immédiatement.

## 🟠 6. « Tricher » sur les bords avec le signal propre

```matlab
y = s_propre;                  % initialisation
for n = M:N
    y(n) = mean(x(n-M+1:n));
end
```

Les $M-1$ premiers points de la sortie sont recopiés depuis la **vérité**, inconnue en pratique. Le résultat paraît meilleur qu'il ne l'est.

✅ **Règle :** là où la fenêtre n'est pas complète, la sortie vaut `NaN` (`moyenne_mobile` le fait), et ces points sont exclus du calcul d'erreur.

## 🟠 7. Appeler `ztrans` sur un vecteur de nombres

```matlab
g = [1 2 1 2 1];
ztrans(g, z)       % -> [z/(z-1), 2*z/(z-1), z/(z-1), 2*z/(z-1), z/(z-1)]
```

`ztrans` traite chaque **nombre** comme une suite constante (un échelon), et non le vecteur comme la suite $x[0], \dots, x[4]$. Le résultat n'est pas la transformée attendue. Ce comportement a été vérifié sous MATLAB R2017a.

✅ **Deux solutions correctes** (vérifiées) :

```matlab
% 1) appliquer la définition : X(z) = somme x[n] z^-n
X = sum([1 2 1 2 1] .* z.^-(0:4));

% 2) écrire la suite avec des impulsions de Kronecker
syms n z
x = kroneckerDelta(n) + 2*kroneckerDelta(n-1) + kroneckerDelta(n-2) ...
    + 2*kroneckerDelta(n-3) + kroneckerDelta(n-4);
simplify(ztrans(x, n, z))   % -> (z^4 + 2*z^3 + z^2 + 2*z + 1)/z^4
```

## 🟠 8. Construire un système à temps continu pour un problème discret

```matlab
H = tf(num, den);    % sans période d'échantillonnage : système CONTINU (variable s)
pzmap(H)             % trace dans le plan s, et non dans le plan z
```

✅ **Règle :** pour un filtre numérique, il faut préciser la période d'échantillonnage, `tf(num, den, Ts)` ou `tf(num, den, -1)` si elle n'est pas spécifiée. Avec la Signal Processing Toolbox, on peut aussi utiliser `zplane(b, a)`. Sans toolbox, `roots` suffit : c'est ce que fait ce dépôt.

## 🟢 9. Ignorer le régime transitoire de `filter`

`filter(B, 1, x)` (ou `scipy.signal.lfilter`) suppose $x[n] = 0$ avant le début du signal. Les $M-1$ premières sorties sont donc tirées vers 0 (figure 6). Ce n'est pas une erreur, mais il faut le savoir avant d'interpréter le début d'un signal filtré.

## 🟢 10. Ne pas fixer la graine aléatoire

Sans `rng(graine)` (MATLAB) ou `np.random.default_rng(graine)` (Python), chaque exécution donne des figures différentes, et personne ne peut reproduire vos chiffres.

## 🟢 11. Autres détails qui comptent

* Libellés d'axes faux : « t (s) » pour un indice d'échantillon $n$.
* Variables mal nommées ou mal commentées : `Var = 1e-2 % variable` pour une **variance**.
* Moyenne divisée par la mauvaise longueur : `sum(D)/length(s)` alors que `D` est plus court que `s`.
* Point-virgule oublié en MATLAB : un vecteur de 100 valeurs s'affiche dans la console.
* Boucles inutiles qui recopient un vecteur élément par élément.
