function e = eqm(y, reference)
%EQM  Erreur quadratique moyenne entre un signal et sa référence.
%
%   e = eqm(y, reference) = moyenne de (y - reference)^2
%
%   Les points où y vaut NaN (bords non calculables du filtre) sont ignorés.
%   La référence doit être le signal PROPRE (sans bruit) : on mesure ainsi à
%   quel point le filtre retrouve la vérité, pas à quel point il ressemble
%   à la mesure bruitée.

ok = ~isnan(y);
e = mean((y(ok) - reference(ok)).^2);
end
