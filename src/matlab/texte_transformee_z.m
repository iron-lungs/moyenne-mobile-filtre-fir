function txt = texte_transformee_z(c, nom)
%TEXTE_TRANSFORMEE_Z  Écrit la transformée en Z d'une suite finie.
%
%   txt = texte_transformee_z([1 2 1 2 1], 'X')
%   -> 'X(z) = 1 + 2 z^-1 + 1 z^-2 + 2 z^-3 + 1 z^-4'
%
%   Par définition, pour une suite finie x[0], ..., x[N-1] :
%       X(z) = somme_{n=0}^{N-1} x[n] z^(-n)
%   La transformée en Z d'une suite finie est donc un polynôme en z^-1 dont
%   les coefficients sont... les échantillons eux-mêmes.

termes = cell(1, numel(c));
for n = 0:numel(c)-1
    v = num2str(c(n+1), '%g');
    if n == 0
        termes{n+1} = v;
    else
        termes{n+1} = sprintf('%s z^-%d', v, n);
    end
end
txt = sprintf('%s(z) = %s', nom, strjoin(termes, ' + '));
end
