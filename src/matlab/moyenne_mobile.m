function y = moyenne_mobile(x, M, mode)
%MOYENNE_MOBILE  Filtre à moyenne mobile (filtre FIR à fenêtre rectangulaire).
%
%   y = moyenne_mobile(x, M)            moyenne mobile CAUSALE (par défaut)
%   y = moyenne_mobile(x, M, 'causal')  y[n] = (1/M) * somme_{k=0}^{M-1} x[n-k]
%   y = moyenne_mobile(x, M, 'centre')  y[n] = (1/M) * somme_{k=-K}^{K} x[n+k]
%                                       avec K = (M-1)/2  (M doit être impair)
%
%   Entrées
%     x    : signal échantillonné (vecteur)
%     M    : longueur de la fenêtre, entier >= 1
%     mode : 'causal' (n'utilise que le passé, comme un appareil en temps
%            réel) ou 'centre' (utilise passé et futur, possible seulement
%            quand tout le signal est déjà enregistré)
%
%   Sortie
%     y    : signal lissé, de même taille que x. Aux bords, là où la fenêtre
%            sortirait du signal, y vaut NaN : on n'invente pas de valeurs.
%
%   Idée clé : une moyenne mobile est une CONVOLUTION du signal avec la
%   réponse impulsionnelle h = [1/M, 1/M, ..., 1/M] (M valeurs).
%   conv(..., 'valid') ne garde que les positions où la fenêtre est pleine.

if nargin < 3
    mode = 'causal';
end
if ~isscalar(M) || M < 1 || M ~= round(M)
    error('moyenne_mobile:M', fr('M doit être un entier >= 1.'));
end
if M > numel(x)
    error('moyenne_mobile:M', ...
          fr('La fenêtre (M = %d) est plus longue que le signal (%d points).'), ...
          M, numel(x));
end

h = ones(1, M) / M;                  % réponse impulsionnelle du filtre
moyennes = conv(x(:).', h, 'valid'); % une valeur par fenêtre complète
y = nan(1, numel(x));

switch mode
    case 'causal'
        % La fenêtre x(n-M+1 .. n) est complète à partir de n = M.
        y(M:end) = moyennes;
    case 'centre'
        if mod(M, 2) == 0
            error('moyenne_mobile:M', fr('En mode centré, M doit être impair.'));
        end
        K = (M - 1) / 2;
        % La fenêtre x(n-K .. n+K) est complète pour n = K+1 .. N-K.
        y(K+1:end-K) = moyennes;
    otherwise
        error('moyenne_mobile:mode', fr('mode inconnu : utilisez ''causal'' ou ''centre''.'));
end

y = reshape(y, size(x));
end
