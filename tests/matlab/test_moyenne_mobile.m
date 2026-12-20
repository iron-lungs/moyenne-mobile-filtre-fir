function tests = test_moyenne_mobile
%TEST_MOYENNE_MOBILE  Tests qui vérifient la PHYSIQUE du filtre, pas seulement le code.
%
%   Lancer depuis la racine du dépôt :
%       results = runtests('tests/matlab')
%
%   Chaque test correspond à une propriété que l'on peut démontrer à la main
%   (voir docs/theorie.md). Si un test échoue, c'est que le code ne respecte
%   plus la théorie.

tests = functiontests(localfunctions);
end

function setupOnce(testCase)
ici = fileparts(mfilename('fullpath'));
testCase.TestData.chemin = fullfile(ici, '..', '..', 'src', 'matlab');
addpath(testCase.TestData.chemin);
end

function teardownOnce(testCase)
rmpath(testCase.TestData.chemin);
end

% --- 1. Définition -----------------------------------------------------------
function test_definition_directe(testCase)
% y[n] = moyenne des M derniers échantillons, calculée avec une simple boucle
rng(1);
x = randn(1, 50);
M = 7;
y = moyenne_mobile(x, M, 'causal');
y_boucle = nan(1, 50);
for n = M:50
    y_boucle(n) = mean(x(n-M+1:n));
end
verifyEqual(testCase, y, y_boucle, 'AbsTol', 1e-12);
end

function test_identique_a_filter(testCase)
% Après le régime transitoire, notre filtre = filter(B, 1, x) de MATLAB
rng(2);
x = rand(1, 100);
M = 9;
y = moyenne_mobile(x, M);
y_ref = filter(ones(1, M)/M, 1, x);
verifyEqual(testCase, y(M:end), y_ref(M:end), 'AbsTol', 1e-12);
end

% --- 2. Cas limites physiques --------------------------------------------------
function test_M_egal_1_ne_change_rien(testCase)
x = randn(1, 30);
verifyEqual(testCase, moyenne_mobile(x, 1), x, 'AbsTol', 1e-15);
end

function test_constante_conservee(testCase)
% Gain à fréquence nulle H(z=1) = 1 : une constante traverse le filtre intacte
x = 3.7 * ones(1, 40);
y = moyenne_mobile(x, 11, 'centre');
verifyEqual(testCase, y(~isnan(y)), 3.7 * ones(1, 30), 'AbsTol', 1e-12);
end

function test_rampe_centree_exacte_et_retard_causal(testCase)
% Une droite est conservée exactement par la moyenne centrée ;
% la moyenne causale la retarde de (M-1)/2 échantillons.
n = 0:59;
x = 2*n + 5;
M = 9;
yc = moyenne_mobile(x, M, 'centre');
verifyEqual(testCase, yc(~isnan(yc)), x(~isnan(yc)), 'AbsTol', 1e-10);
ya = moyenne_mobile(x, M, 'causal');
ok = ~isnan(ya);
verifyEqual(testCase, ya(ok), 2*(n(ok) - (M-1)/2) + 5, 'AbsTol', 1e-10);
end

function test_frequence_annulee(testCase)
% Une sinusoïde de période exactement M échantillons est totalement supprimée :
% sa fréquence f = fs/M est un zéro de H.
M = 20;
n = 0:199;
x = sin(2*pi*n/M + 0.3);
y = moyenne_mobile(x, M);
verifyLessThan(testCase, max(abs(y(~isnan(y)))), 1e-12);
end

function test_attenuation_sinus(testCase)
% Amplitude de sortie (mode centré) = A * G(f), G = sin(pi f M/fs) / (M sin(pi f/fs))
fs = 2000; f = 10; M = 41;
t = (0:3999)/fs;
y = moyenne_mobile(sin(2*pi*f*t), M, 'centre');
G = sin(pi*f*M/fs) / (M*sin(pi*f/fs));
verifyEqual(testCase, max(y), G, 'RelTol', 1e-4);
end

% --- 3. Domaine fréquentiel et transformée en Z ---------------------------------
function test_reponse_frequentielle_forme_fermee(testCase)
fs = 2000; M = 13;
f = linspace(1, 999, 500);
H = reponse_frequentielle(M, f, fs);
G = abs(sin(pi*f*M/fs) ./ (M*sin(pi*f/fs)));
verifyEqual(testCase, abs(H), G, 'AbsTol', 1e-12);
% phase linéaire : H * exp(+i pi f (M-1)/fs) est réel
verifyLessThan(testCase, max(abs(imag(H .* exp(1i*pi*f*(M-1)/fs)))), 1e-12);
verifyEqual(testCase, reponse_frequentielle(M, 0, fs), 1, 'AbsTol', 1e-15);
end

function test_zeros_sur_cercle_unite(testCase)
% Les zéros de H(z) sont les racines M-ièmes de l'unité, sauf z = 1
M = 9;
z = roots(ones(1, M));
verifyEqual(testCase, abs(z), ones(M-1, 1), 'AbsTol', 1e-10);
attendus = exp(2i*pi*(1:M-1)'/M);
verifyEqual(testCase, sort(angle(z)), sort(angle(attendus)), 'AbsTol', 1e-8);
end

function test_convolution_egale_produit_de_polynomes(testCase)
% Y(z) = H(z) X(z) : multiplier les polynômes en z^-1 = convoluer les suites
x = [1 2 1 2 1];
h = [1 1] / 2;
verifyEqual(testCase, conv(x, h), [0.5 1.5 1.5 1.5 1.5 0.5], 'AbsTol', 1e-15);
% vérification indépendante : évaluer X(z) H(z) et Y(z) en un z complexe quelconque
z0 = 0.7 + 0.4i;
X = polyval(fliplr(x), 1/z0);   % somme x[n] z0^-n
H = polyval(fliplr(h), 1/z0);
Y = polyval(fliplr(conv(x, h)), 1/z0);
verifyEqual(testCase, Y, X*H, 'AbsTol', 1e-12);
end

% --- 4. Statistique du bruit et compromis biais-variance -------------------------
function test_variance_du_bruit_divisee_par_M(testCase)
rng(3);
sigma2 = 0.01; M = 25;
b = sqrt(sigma2) * randn(1, 200000);
y = moyenne_mobile(b, M);
verifyEqual(testCase, var(y(~isnan(y))), sigma2/M, 'RelTol', 0.03);
end

function test_eqm_mesuree_proche_theorie(testCase)
p = parametres();
[~, s, b] = generer_signaux(p);
x = s + b;
for M = [5 21 61]
    for mode = {'causal', 'centre'}
        e  = eqm(moyenne_mobile(x, M, mode{1}), s);
        et = eqm_theorique(M, p, mode{1});
        verifyEqual(testCase, e, et, 'RelTol', 0.25, ...
                    sprintf('M = %d, mode %s', M, mode{1}));
    end
end
end

function test_optimum_biais_variance(testCase)
% La théorie prédit un minimum d'erreur strictement à l'intérieur du balayage
p = parametres();
Ms = p.M_balayage;
e = eqm_theorique(Ms, p, 'centre');
[~, i] = min(e);
verifyGreaterThan(testCase, i, 1);
verifyLessThan(testCase, i, numel(Ms));
verifyLessThan(testCase, min(e), p.sigma2);   % filtrer aide vraiment
end

function test_texte_transformee_z(testCase)
verifyEqual(testCase, texte_transformee_z([1 2 1 2 1], 'X'), ...
            'X(z) = 1 + 2 z^-1 + 1 z^-2 + 2 z^-3 + 1 z^-4');
end
