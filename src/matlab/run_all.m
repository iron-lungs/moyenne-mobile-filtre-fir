function run_all(afficher)
%RUN_ALL  Reproduit TOUS les résultats du projet (figures + tableau d'erreurs).
%
%   Depuis MATLAB, placez-vous dans src/matlab puis tapez :
%       run_all            % calcule, affiche et enregistre les figures
%       run_all(false)     % idem sans ouvrir de fenêtres (mode « batch »)
%
%   Sorties (dans results/matlab/) :
%       fig1_signaux.png                signal propre et signal bruité
%       fig2_lissage.png                moyenne mobile causale vs centrée
%       fig3_eqm.png                    erreur en fonction de M (biais-variance)
%       fig4_reponse_frequentielle.png  gain |H(f)| en décibels
%       fig5_poles_zeros.png            zéros de H(z) sur le cercle unité
%       fig6_filter.png                 notre filtre vs filter() de MATLAB
%       fig7_transformee_z.png          exemple de transformée en Z
%       eqm.csv                         valeurs numériques de la figure 3
%
%   Aucune toolbox n'est nécessaire : seulement MATLAB (testé sous R2017a).
%   Équivalent Python : python src/python/run_all.py

if nargin < 1
    afficher = true;
end

ici     = fileparts(mfilename('fullpath'));
racine  = fileparts(fileparts(ici));
dossier = fullfile(racine, 'results', 'matlab');
if ~exist(dossier, 'dir')
    mkdir(dossier);
end
if afficher
    visible = 'on';
else
    visible = 'off';
end

% ---------------------------------------------------------------------------
% 1. Paramètres et signaux
% ---------------------------------------------------------------------------
p = parametres();
[t, s, b] = generer_signaux(p);
x = s + b;                                   % mesure = signal utile + bruit

% Signal composé : fondamental à f0 + harmonique à 2 f0, sur le MÊME axe de temps
s2 = p.A*sin(2*pi*p.f0*t) + p.A*cos(2*pi*2*p.f0*t);
x2 = s2 + b;

fprintf('%s\n', fr('=== Moyenne mobile et filtre FIR : reproduction des résultats ==='));
fprintf(fr('fs = %g Hz, f0 = %g Hz, %d échantillons, variance du bruit = %g\n'), ...
        p.fs, p.f0, numel(t), p.sigma2);
fprintf(fr('Variance mesurée du bruit : %.5f (attendu %.5f)\n'), var(b), p.sigma2);

% ---------------------------------------------------------------------------
% 2. Figures
% ---------------------------------------------------------------------------
figure_signaux(t, s, x, s2, x2, p, visible, dossier);
figure_lissage(t, s, x, s2, x2, p, visible, dossier);
[M_opt, e_opt] = figure_eqm(s, x, p, visible, dossier);
figure_reponse_frequentielle(p, visible, dossier);
figure_poles_zeros(p, visible, dossier);
figure_filter(p, visible, dossier);
figure_transformee_z(p, visible, dossier);

fprintf(fr('EQM sans filtre            : %.2e\n'), eqm(x, s));
fprintf(fr('Meilleur M (mode centré)   : M = %d, EQM = %.2e\n'), M_opt, e_opt);
fprintf(fr('Figures enregistrées dans  : %s\n'), dossier);
end

% ===========================================================================
% Fonctions locales : une par figure
% ===========================================================================

function enregistrer(fig, dossier, nom)
print(fig, fullfile(dossier, nom), '-dpng', '-r130');
end

% ---------------------------------------------------------------------------
function figure_signaux(t, s, x, s2, x2, p, visible, dossier)
% Figure 1 : à quoi ressemble la mesure ?
fig = figure('Visible', visible, 'Position', [100 100 900 600], 'Color', 'w');

subplot(2, 1, 1); hold on; grid on; box on;
plot(t, x, 'Color', [0.55 0.70 0.95]);
plot(t, s, 'r', 'LineWidth', 1.5);
xlim([0 0.2]);
legend({fr('mesure bruitée x = s + b'), 'signal utile s'}, 'Location', 'northeast');
title(fr(sprintf('(a) Sinusoïde f_0 = %g Hz + bruit blanc (\\sigma^2 = %g)', p.f0, p.sigma2)));
ylabel('amplitude');

subplot(2, 1, 2); hold on; grid on; box on;
plot(t, x2, 'Color', [0.55 0.70 0.95]);
plot(t, s2, 'r', 'LineWidth', 1.5);
xlim([0 0.2]);
legend({fr('mesure bruitée'), 'signal utile'}, 'Location', 'northeast');
title(fr(sprintf('(b) Signal composé : sin(2\\pi %g t) + cos(2\\pi %g t) + bruit', p.f0, 2*p.f0)));
xlabel('temps t (s)'); ylabel('amplitude');

enregistrer(fig, dossier, 'fig1_signaux.png');
end

% ---------------------------------------------------------------------------
function figure_lissage(t, s, x, s2, x2, p, visible, dossier)
% Figure 2 : effet de la longueur M, causal (retard) vs centré (pas de retard)
fig = figure('Visible', visible, 'Position', [100 100 900 850], 'Color', 'w');
couleurs = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];
modes  = {'causal', 'centre'};
titres = {fr('(a) Moyenne mobile CAUSALE : le signal lissé est en retard'), ...
          fr('(b) Moyenne mobile CENTRÉE : aucun retard, mais atténuation si M est grand')};

for i = 1:2
    subplot(3, 1, i); hold on; grid on; box on;
    plot(t, x, 'Color', [0.80 0.80 0.80]);
    plot(t, s, 'k--', 'LineWidth', 1.2);
    noms = {fr('mesure bruitée'), 'signal utile'};
    for j = 1:numel(p.M_exemples)
        M = p.M_exemples(j);
        plot(t, moyenne_mobile(x, M, modes{i}), 'Color', couleurs(j, :), 'LineWidth', 1.4);
        noms{end+1} = sprintf('M = %d', M); %#ok<AGROW>
    end
    xlim([0 0.2]); ylim([-1.5 1.5]);
    legend(noms, 'Location', 'eastoutside');
    title(titres{i}); ylabel('amplitude');
end

% (c) Signal composé : l'harmonique à 2 f0 est plus atténuée que le fondamental
%     (pour M = 41 : gain 0,93 à 10 Hz mais 0,75 à 20 Hz)
M = 41;
subplot(3, 1, 3); hold on; grid on; box on;
plot(t, x2, 'Color', [0.80 0.80 0.80]);
plot(t, s2, 'k--', 'LineWidth', 1.2);
plot(t, moyenne_mobile(x2, M, 'centre'), 'Color', couleurs(2, :), 'LineWidth', 1.4);
xlim([0 0.2]); ylim([-2.2 2.2]);
legend({fr('mesure bruitée'), 'signal utile', fr(sprintf('centrée, M = %d', M))}, ...
       'Location', 'eastoutside');
title(fr('(c) Signal composé : chaque fréquence est atténuée différemment'));
xlabel('temps t (s)'); ylabel('amplitude');

enregistrer(fig, dossier, 'fig2_lissage.png');
end

% ---------------------------------------------------------------------------
function [M_opt, e_opt] = figure_eqm(s, x, p, visible, dossier)
% Figure 3 : erreur quadratique moyenne en fonction de M (mesure vs théorie)
Ms = p.M_balayage;
e_causal = zeros(size(Ms));
e_centre = zeros(size(Ms));
for j = 1:numel(Ms)
    e_causal(j) = eqm(moyenne_mobile(x, Ms(j), 'causal'), s);
    e_centre(j) = eqm(moyenne_mobile(x, Ms(j), 'centre'), s);
end
th_causal = eqm_theorique(Ms, p, 'causal');
th_centre = eqm_theorique(Ms, p, 'centre');

[e_opt, i_opt] = min(e_centre);
M_opt = Ms(i_opt);
[~, i_th] = min(th_centre);

fig = figure('Visible', visible, 'Position', [100 100 900 550], 'Color', 'w');
axes('YScale', 'log'); hold on; grid on; box on;
plot(Ms, e_causal, 'o', 'Color', [0.85 0.33 0.10], 'MarkerSize', 4);
plot(Ms, th_causal, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.3);
plot(Ms, e_centre, 's', 'Color', [0.00 0.45 0.74], 'MarkerSize', 4);
plot(Ms, th_centre, '-', 'Color', [0.00 0.45 0.74], 'LineWidth', 1.3);
plot([Ms(1) Ms(end)], [p.sigma2 p.sigma2], 'k:', 'LineWidth', 1.2);
plot(M_opt, e_opt, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'y');
legend({fr('causale : mesure'), fr('causale : théorie'), ...
        fr('centrée : mesure'), fr('centrée : théorie'), ...
        fr('sans filtre (\sigma^2)'), ...
        fr(sprintf('optimum mesuré : M = %d (théorie : %d)', M_opt, Ms(i_th)))}, ...
       'Location', 'southeast');
xlabel(fr('longueur de la fenêtre M (échantillons)'));
ylabel(fr('erreur quadratique moyenne'));
title(fr('Compromis biais-variance : il existe une longueur de fenêtre optimale'));
xlim([0 Ms(end)+1]);

enregistrer(fig, dossier, 'fig3_eqm.png');

% Tableau des valeurs, pour comparer avec la version Python
T = [Ms(:), e_causal(:), th_causal(:), e_centre(:), th_centre(:)];
fid = fopen(fullfile(dossier, 'eqm.csv'), 'w');
fprintf(fid, 'M,eqm_causal_mesure,eqm_causal_theorie,eqm_centre_mesure,eqm_centre_theorie\n');
fprintf(fid, '%d,%.6e,%.6e,%.6e,%.6e\n', T.');
fclose(fid);
end

% ---------------------------------------------------------------------------
function figure_reponse_frequentielle(p, visible, dossier)
% Figure 4 : gain du filtre en fonction de la fréquence
f = linspace(0, 500, 5001);
couleurs = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];

fig = figure('Visible', visible, 'Position', [100 100 900 500], 'Color', 'w');
hold on; grid on; box on;
noms = {};
for j = 1:numel(p.M_exemples)
    M = p.M_exemples(j);
    G = abs(reponse_frequentielle(M, f, p.fs));
    plot(f, 20*log10(max(G, 1e-6)), 'Color', couleurs(j, :), 'LineWidth', 1.3);
    noms{end+1} = sprintf('M = %d', M); %#ok<AGROW>
end
plot([p.f0 p.f0], [-60 5], 'k--');
plot([2*p.f0 2*p.f0], [-60 5], 'k:');
noms = [noms, {sprintf('f_0 = %g Hz', p.f0), sprintf('2 f_0 = %g Hz', 2*p.f0)}];
ylim([-60 5]);
legend(noms, 'Location', 'northeast');
xlabel(fr('fréquence f (Hz)'));
ylabel('gain 20 log_{10}|H(f)|  (dB)');
title(fr(sprintf(['Réponse en fréquence : passe-bas, zéros en f = k f_s / M, ', ...
                  'lobes secondaires vers -13 dB  (f_s = %g Hz)'], p.fs)));

enregistrer(fig, dossier, 'fig4_reponse_frequentielle.png');
end

% ---------------------------------------------------------------------------
function figure_poles_zeros(p, visible, dossier)
% Figure 5 : H(z) = (1/M)(1 + z^-1 + ... + z^-(M-1)) = (z^(M-1) + ... + 1) / (M z^(M-1))
M = p.M_pz;
zeros_H = roots(ones(1, M));          % racines de z^(M-1) + ... + z + 1
theta = linspace(0, 2*pi, 400);

fig = figure('Visible', visible, 'Position', [100 100 600 600], 'Color', 'w');
hold on; grid on; box on; axis equal;
plot(cos(theta), sin(theta), 'k:');
plot(real(zeros_H), imag(zeros_H), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, ...
     'Color', [0.00 0.45 0.74]);
plot(0, 0, 'x', 'MarkerSize', 12, 'LineWidth', 2, 'Color', [0.85 0.33 0.10]);
plot(1, 0, 'p', 'MarkerSize', 12, 'Color', [0.47 0.67 0.19], 'MarkerFaceColor', [0.47 0.67 0.19]);
text(0.06, -0.10, sprintf('%d', M-1), 'Color', [0.85 0.33 0.10], 'FontWeight', 'bold');
xlim([-1.4 1.4]); ylim([-1.4 1.4]);
legend({fr('cercle unité |z| = 1'), sprintf(fr('%d zéros : z = e^{2i\\pik/%d}, k = 1..%d'), M-1, M, M-1), ...
        fr(sprintf('pôle d''ordre %d en z = 0', M-1)), fr('z = 1 (fréquence nulle) : pas de zéro')}, ...
       'Location', 'southoutside');
xlabel(fr('partie réelle de z')); ylabel(fr('partie imaginaire de z'));
title(fr(sprintf('Pôles et zéros de la moyenne mobile, M = %d', M)));

enregistrer(fig, dossier, 'fig5_poles_zeros.png');
end

% ---------------------------------------------------------------------------
function figure_filter(p, visible, dossier)
% Figure 6 : notre moyenne mobile = filter(B, A, x) de MATLAB avec B = ones(1,L)/L, A = 1
L = p.M_pz;
rng(p.graine, 'twister');
x = 100 * rand(1, 100);                     % signal aléatoire uniforme sur [0, 100]
y_filter = filter(ones(1, L)/L, 1, x);      % filtre FIR de MATLAB
y_nous   = moyenne_mobile(x, L, 'causal');  % notre implémentation
n = 0:numel(x)-1;

fig = figure('Visible', visible, 'Position', [100 100 900 450], 'Color', 'w');
hold on; grid on; box on;
patch([0 L-1.5 L-1.5 0], [0 0 100 100], [1 0.9 0.8], 'EdgeColor', 'none');
plot(n, x, '.-', 'Color', [0.75 0.75 0.75]);
plot(n, y_filter, 'o', 'Color', [0.85 0.33 0.10], 'MarkerSize', 6);
plot(n, y_nous, '.-', 'Color', [0.00 0.45 0.74], 'LineWidth', 1.3);
legend({fr(sprintf('régime transitoire (n < %d)', L-1)), fr('signal aléatoire x[n]'), ...
        sprintf('filter(ones(1,%d)/%d, 1, x)', L, L), 'moyenne_mobile(x, 9)'}, ...
       'Location', 'southoutside', 'Interpreter', 'none', 'Orientation', 'horizontal');
xlabel(fr('indice de l''échantillon n')); ylabel('amplitude');
title(fr(sprintf(['filter() suppose x[n] = 0 avant le début : ses %d premières sorties ', ...
                  'sont tirées vers 0. Ensuite, les deux coïncident.'], L-1)));

enregistrer(fig, dossier, 'fig6_filter.png');
fprintf(fr('Écart max. moyenne_mobile / filter (après transitoire) : %.1e\n'), ...
        max(abs(y_nous(L:end) - y_filter(L:end))));
end

% ---------------------------------------------------------------------------
function figure_transformee_z(p, visible, dossier)
% Figure 7 : transformée en Z d'une suite finie, et Y(z) = H(z) X(z)
x = p.x_tz;
h = [1 1] / 2;              % moyenne mobile sur M = 2 échantillons
y = conv(x, h);             % convolution = produit des polynômes en z^-1

fprintf('%s\n', texte_transformee_z(x, 'X'));
fprintf('%s\n', texte_transformee_z(h, 'H'));
fprintf('%s\n', texte_transformee_z(y, 'Y'));

zeros_X = roots(x);         % zéros de X(z) = (z^4 + 2z^3 + z^2 + 2z + 1) / z^4
theta = linspace(0, 2*pi, 400);

fig = figure('Visible', visible, 'Position', [100 100 1000 380], 'Color', 'w');

subplot(1, 3, 1); hold on; grid on; box on;
stem(0:numel(x)-1, x, 'filled', 'LineWidth', 1.3);
xlim([-0.5 5.5]); ylim([0 2.5]);
xlabel('n'); title('(a) x[n] = [1 2 1 2 1]');

subplot(1, 3, 2); hold on; grid on; box on;
stem(0:numel(y)-1, y, 'filled', 'LineWidth', 1.3, 'Color', [0.85 0.33 0.10]);
xlim([-0.5 5.5]); ylim([0 2.5]);
xlabel('n'); title(fr('(b) y = x * h,  h = [1/2 1/2]'));

subplot(1, 3, 3); hold on; grid on; box on; axis equal;
plot(cos(theta), sin(theta), 'k:');
plot(real(zeros_X), imag(zeros_X), 'o', 'MarkerSize', 9, 'LineWidth', 1.5);
plot(0, 0, 'x', 'MarkerSize', 11, 'LineWidth', 2, 'Color', [0.85 0.33 0.10]);
text(0.08, -0.18, '4', 'Color', [0.85 0.33 0.10], 'FontWeight', 'bold');
xlim([-2.1 1.3]); ylim([-1.4 1.4]);
xlabel('Re z'); ylabel('Im z');
title(fr('(c) zéros (o) et pôles (x) de X(z)'));

enregistrer(fig, dossier, 'fig7_transformee_z.png');
end
