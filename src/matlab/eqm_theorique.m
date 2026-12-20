function e = eqm_theorique(M, p, mode)
%EQM_THEORIQUE  Erreur quadratique moyenne prédite par la théorie.
%
%   e = eqm_theorique(M, p, mode)   (M peut être un vecteur)
%
%   Pour x = A sin(2 pi f0 t) + bruit blanc de variance sigma2, l'erreur du
%   signal filtré se décompose en deux termes indépendants :
%
%     EQM(M) =  sigma2 / M                   <- bruit résiduel (VARIANCE)
%             + (A^2/2) * |Hm(f0) - 1|^2      <- déformation du signal (BIAIS)
%
%   - Le bruit est moyenné sur M échantillons indépendants : sa variance
%     est divisée par M. Plus M est grand, mieux c'est.
%   - Mais le filtre modifie aussi le signal utile : il l'atténue (|H| < 1)
%     et, en mode causal, le retarde de (M-1)/2 échantillons. Plus M est
%     grand, pire c'est.
%   Il existe donc une longueur M optimale : c'est le compromis biais-variance.
%
%   mode = 'causal' : Hm = H, retard compris
%   mode = 'centre' : Hm = H * exp(+i*pi*f0*(M-1)/fs), retard retiré (Hm réel)

e = zeros(size(M));
for j = 1:numel(M)
    H = reponse_frequentielle(M(j), p.f0, p.fs);
    if strcmp(mode, 'centre')
        H = H * exp(1i*pi*p.f0*(M(j)-1)/p.fs);   % compense le retard (M-1)/2
    end
    e(j) = p.sigma2 / M(j) + p.A^2/2 * abs(H - 1)^2;
end
end
