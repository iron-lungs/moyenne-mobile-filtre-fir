function s = fr(s)
%FR  Corrige l'affichage des accents sur les anciennes versions de MATLAB.
%
%   Les fichiers de ce dépôt sont encodés en UTF-8 (le standard de GitHub
%   et de MATLAB depuis R2020a). Avant R2020a, MATLAB sous Windows lit les
%   fichiers .m en Windows-1252 : « é » y devient « Ã© ».
%
%   fr(texte) détecte ce cas (présence des caractères Ã ou Â, qui n'existent
%   pas en français) et reconvertit le texte. Sur une version récente de
%   MATLAB, le texte est déjà correct et fr ne change rien.
%
%   Ce n'est pas de la physique : vous pouvez ignorer ce fichier.

if ischar(s) && any(s == char(195) | s == char(194))
    s = native2unicode(unicode2native(s, 'windows-1252'), 'UTF-8');
end
end
