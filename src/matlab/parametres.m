function p = parametres()
%PARAMETRES  Tous les paramètres physiques et numériques du projet.
%
%   p = parametres() renvoie une structure. C'est le SEUL endroit où l'on
%   fixe des valeurs numériques : les figures, les tests et le cours
%   lisent tous cette fonction. Pour expérimenter, modifiez une valeur ici
%   puis relancez run_all.
%
%   Équivalent Python : src/python/moyenne_mobile.py, classe Parametres.

% --- Signal utile : s(t) = A sin(2 pi f0 t) ------------------------------
p.A      = 1;            % amplitude                               [u.a.]
p.f0     = 10;           % fréquence du signal                     [Hz]
p.Ns     = 200;          % nombre d'échantillons par période       [-]
p.fs     = p.f0 * p.Ns;  % fréquence d'échantillonnage (2000 Hz)   [Hz]
p.duree  = 1;            % durée du signal (10 périodes)           [s]

% --- Bruit blanc gaussien b ~ N(0, sigma2) ----------------------------------
p.sigma2 = 1e-2;         % variance du bruit (écart-type 0,1)      [u.a.^2]
p.graine = 2019;         % graine du générateur aléatoire -> résultats reproductibles

% --- Filtres étudiés ---------------------------------------------------------
p.M_exemples = [5 21 61];   % longueurs de fenêtre montrées sur les figures
p.M_balayage = 1:2:251;     % longueurs (impaires) pour la courbe d'erreur
p.M_pz       = 9;           % longueur utilisée pour le diagramme pôles-zéros

% --- Exemple de transformée en Z calculée « à la main » ----------------------
p.x_tz = [1 2 1 2 1];       % x[0], x[1], ..., x[4]
end
