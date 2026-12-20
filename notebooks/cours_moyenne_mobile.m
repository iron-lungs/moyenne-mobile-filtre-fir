%% Lisser un signal bruité : la moyenne mobile, un filtre numérique
% Version MATLAB du cours notebooks/cours_moyenne_mobile.ipynb (niveau L2).
% Les explications détaillées et les démonstrations se trouvent dans le
% notebook et dans docs/theorie.md. Ce script en reprend toutes les étapes de calcul.
%
% Mode d'emploi :
%   1. placez-vous dans le dossier notebooks/ ;
%   2. exécutez les sections une à une (Ctrl + Entrée) ;
%   3. astuce : clic droit sur le fichier > « Open as Live Script » pour en
%      faire un document interactif.
%
% Aucune toolbox n'est nécessaire.

if exist('moyenne_mobile', 'file') ~= 2
    addpath(fullfile('..', 'src', 'matlab'));
end
p = parametres();
fprintf(fr('signal : A = %g, f0 = %g Hz, %d échantillons/période -> fs = %g Hz\n'), ...
        p.A, p.f0, p.Ns, p.fs);
fprintf(fr('bruit  : variance sigma2 = %g, graine = %d\n'), p.sigma2, p.graine);

%% 1. Le modèle : un signal utile noyé dans du bruit
%   x[n] = A sin(2 pi f0 n / fs) + b[n]
% Hypothèses : bruit BLANC (valeurs indépendantes), GAUSSIEN, de moyenne
% nulle et de variance sigma2, ADDITIF et indépendant du signal.

[t, s, b] = generer_signaux(p);
x = s + b;

figure; hold on; grid on;
plot(t, x, 'Color', [0.55 0.70 0.95]);
plot(t, s, 'r', 'LineWidth', 1.5);
xlim([0 0.2]); xlabel('t (s)');
legend({fr('mesure x = s + b'), 'signal utile s'});
fprintf(fr('variance mesurée du bruit : %.5f (attendu %g)\n'), var(b), p.sigma2);

%% 2. L'idée : moyenner les M derniers points
%   y[n] = (1/M) * somme_{k=0}^{M-1} x[n-k]
% Moyenner M valeurs indépendantes de variance sigma2 donne une variance
% (1/M^2) * M * sigma2 = sigma2 / M. On le vérifie sur un bruit long : les
% valeurs filtrées voisines sont corrélées, il faut beaucoup de fenêtres.

rng(0, 'twister');
b_long = sqrt(p.sigma2) * randn(1, 200000);
for M = [1 4 16 64]
    yb = moyenne_mobile(b_long, M);
    fprintf(fr('M = %3d : variance du bruit filtré = %.2e   théorie sigma2/M = %.2e\n'), ...
            M, var(yb(~isnan(yb))), p.sigma2/M);
end

%% 3. Premier prix à payer : le retard
% Pour une droite x[n] = a n + c, la moyenne causale donne x[n - (M-1)/2] :
% la sortie est retardée de (M-1)/2 échantillons. La moyenne CENTRÉE
% (fenêtre symétrique autour de n, M impair) n'a pas de retard, mais elle
% utilise le futur : elle est impossible en temps réel.

modes = {'causal', 'centre'};
figure;
for i = 1:2
    subplot(1, 2, i); hold on; grid on;
    plot(t, x, 'Color', [0.8 0.8 0.8]);
    plot(t, s, 'k--');
    for M = p.M_exemples
        plot(t, moyenne_mobile(x, M, modes{i}), 'LineWidth', 1.4);
    end
    xlim([0 0.2]); xlabel('t (s)'); title(['mode ' modes{i}]);
end
legend({'mesure', 'signal utile', 'M = 5', 'M = 21', 'M = 61'});

%% 4. Second prix à payer : l'atténuation
% Pour x[n] = exp(i w n), la somme géométrique donne y[n] = H(f) x[n] avec
%   H(f) = G(f) * exp(-i pi f (M-1)/fs),   G(f) = sin(pi f M/fs) / (M sin(pi f/fs)).
% |G| <= 1 : le filtre atténue (passe-bas). La phase linéaire est le retard.

for M = p.M_exemples
    y = moyenne_mobile(s, M, 'centre');
    G = sin(pi*p.f0*M/p.fs) / (M*sin(pi*p.f0/p.fs));
    fprintf(fr('M = %3d : amplitude mesurée = %.4f   théorie G(f0) = %.4f\n'), M, max(y), G);
end

%% 5. Le compromis biais-variance
%   EQM(M) = sigma2/M  +  (A^2/2) |H_mode(f0) - 1|^2
%            (variance)   (biais : atténuation, et retard en mode causal)
% La référence de l'erreur est le signal PROPRE s, pas la mesure x.

Ms = p.M_balayage;
e_causal = arrayfun(@(M) eqm(moyenne_mobile(x, M, 'causal'), s), Ms);
e_centre = arrayfun(@(M) eqm(moyenne_mobile(x, M, 'centre'), s), Ms);

figure;
semilogy(Ms, e_causal, 'o', Ms, eqm_theorique(Ms, p, 'causal'), '-', ...
         Ms, e_centre, 's', Ms, eqm_theorique(Ms, p, 'centre'), '-');
hold on; grid on;
plot([Ms(1) Ms(end)], [p.sigma2 p.sigma2], 'k:');
xlabel('M'); ylabel('EQM');
legend({fr('causale : mesure'), fr('causale : théorie'), fr('centrée : mesure'), ...
        fr('centrée : théorie'), 'sans filtre'});
[e_min, i] = min(e_centre);
fprintf(fr('optimum mesuré (centré) : M = %d, EQM = %.2e\n'), Ms(i), e_min);

% Loi d'échelle (M >> 1) : M_opt ~ (18 sigma2 / A^2)^(1/5) * (fs / (pi f0))^(4/5)
for sigma2 = [1e-4 1e-3 1e-2 1e-1]
    q = p; q.sigma2 = sigma2;
    [~, j] = min(eqm_theorique(Ms, q, 'centre'));
    approx = (18*sigma2/q.A^2)^(1/5) * (q.fs/(pi*q.f0))^(4/5);
    fprintf(fr('sigma2 = %.0e : M_opt = %3d   loi d''échelle = %5.1f\n'), sigma2, Ms(j), approx);
end

%% 6. Le point de vue de la transformée en Z
%   X(z) = somme_n x[n] z^(-n)
%   retard : x[n-k] -> z^(-k) X(z)       convolution : h*x -> H(z) X(z)
%   H(z) = (1/M) somme_{k=0}^{M-1} z^(-k) = (z^M - 1) / (M z^(M-1) (z - 1))
% Zéros : z_k = exp(2 i pi k / M), k = 1..M-1, tous sur le cercle unité.
% Pôle : z = 0 (ordre M-1) uniquement, donc filtre FIR toujours stable.
% Sur le cercle unité z = exp(2 i pi f/fs), H(z) = H(f) : chaque zéro
% supprime la fréquence f_k = k fs / M.

M = p.M_pz;
zeros_H = roots(ones(1, M));
theta = linspace(0, 2*pi, 300);
f = linspace(0, 1000, 4001);

figure;
subplot(1, 2, 1); hold on; grid on; axis equal;
plot(cos(theta), sin(theta), 'k:');
plot(real(zeros_H), imag(zeros_H), 'o', 0, 0, 'x', 'MarkerSize', 10);
title(fr(sprintf('plan z, M = %d', M)));
subplot(1, 2, 2); hold on; grid on;
plot(f, 20*log10(max(abs(reponse_frequentielle(M, f, p.fs)), 1e-6)));
for k = 1:M-1
    plot([k k]*p.fs/M, [-60 3], ':', 'Color', [0.85 0.33 0.10]);
end
ylim([-60 3]); xlabel('f (Hz)'); ylabel('gain (dB)');
title(fr('zéros de H(z) <-> fréquences annulées'));
fprintf(fr('|z| des zéros : %s\n'), mat2str(abs(zeros_H).', 12));

% Exercice : quelle fréquence la moyenne mobile M = 20 supprime-t-elle ?
M = 20;
f_annulee = p.fs / M;
n = 0:399;
y = moyenne_mobile(sin(2*pi*f_annulee*n/p.fs), M);
fprintf(fr('f = %g Hz -> amplitude de sortie max = %.1e\n'), f_annulee, max(abs(y(~isnan(y)))));

%% 7. Un calcul à la main : transformée en Z d'une suite finie
%   X(z) = 1 + 2 z^-1 + z^-2 + 2 z^-3 + z^-4
%   H(z) = (1 + z^-1)/2  (moyenne mobile M = 2)
%   Y(z) = H(z) X(z) : produit de polynômes = convolution des suites

x5 = [1 2 1 2 1];
h2 = [1 1] / 2;
y5 = conv(x5, h2);
disp(texte_transformee_z(x5, 'X'));
disp(texte_transformee_z(h2, 'H'));
disp(texte_transformee_z(y5, 'Y'));

z0 = 0.7 + 0.4i;   % vérification en un point quelconque du plan complexe
X = sum(x5 .* z0.^-(0:4)); H = sum(h2 .* z0.^-(0:1)); Y = sum(y5 .* z0.^-(0:5));
fprintf('Y(z0) = %s   H(z0) X(z0) = %s\n', num2str(Y, 12), num2str(H*X, 12));
fprintf(fr('zéros de X(z) : %s\n'), mat2str(roots(x5).', 4));

%% Pour aller plus loin
% Voir docs/extensions.md : moyenne mobile exponentielle (filtre IIR),
% double moyenne mobile (fenêtre triangulaire), données réelles.
