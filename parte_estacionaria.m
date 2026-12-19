function xe = parte_estacionaria(x, P)
% Descarta la fracción inicial (transitorio) de la serie.

xe = x(round(P.frac_transitorio * numel(x)) + 1 : end);
end
