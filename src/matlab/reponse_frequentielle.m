function H = reponse_frequentielle(M, f, fs)
%REPONSE_FREQUENTIELLE  Réponse en fréquence de la moyenne mobile causale.
%
%   H = reponse_frequentielle(M, f, fs)
%
%   C'est la fonction de transfert H(z) = (1/M) * somme_{k=0}^{M-1} z^(-k)
%   évaluée sur le cercle unité, en z = exp(2i*pi*f/fs) :
%
%       H(f) = (1/M) * somme_{k=0}^{M-1} exp(-2i*pi*f*k/fs)
%
%   On la calcule ici directement à partir de cette définition. Les tests
%   vérifient qu'elle coïncide avec la forme fermée
%       |H(f)| = |sin(pi*f*M/fs) / (M*sin(pi*f/fs))|,  phase = -pi*f*(M-1)/fs.
%
%   M  : longueur de la fenêtre
%   f  : fréquence(s) en Hz (scalaire, vecteur ou matrice)
%   fs : fréquence d'échantillonnage en Hz
%   H  : nombres complexes, même taille que f. |H| est le gain (1 = intact,
%        0 = supprimé), angle(H) le déphasage introduit par le filtre.

k = (0:M-1).';                  % colonne : indices de la fenêtre
w = 2*pi*f(:).'/fs;             % ligne : pulsations réduites (rad/échantillon)
H = mean(exp(-1i * k * w), 1);  % (1/M) * somme sur k
H = reshape(H, size(f));
end
