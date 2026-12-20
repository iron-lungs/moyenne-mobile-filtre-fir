function [t, s, b] = generer_signaux(p)
%GENERER_SIGNAUX  Axe des temps, signal utile et bruit (reproductibles).
%
%   [t, s, b] = generer_signaux(p)
%
%   t : instants d'échantillonnage, t(n) = (n-1)/fs, de 0 à p.duree   [s]
%   s : signal utile  s(t) = A sin(2 pi f0 t)
%   b : bruit blanc gaussien de moyenne 0 et de variance p.sigma2
%
%   La graine p.graine fixe le tirage aléatoire : deux exécutions donnent
%   exactement le même bruit (en MATLAB). Python utilise un autre
%   générateur : les bruits diffèrent, mais leurs statistiques sont les mêmes.

rng(p.graine, 'twister');

t = 0 : 1/p.fs : p.duree;
s = p.A * sin(2*pi*p.f0*t);
b = sqrt(p.sigma2) * randn(size(t));
end
