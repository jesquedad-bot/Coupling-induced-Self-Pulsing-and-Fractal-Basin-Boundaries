function s = nombre_comportamiento(c, P)
% Nombre del comportamiento dinámico con código c (ver simular_y_analizar.m).
if c == 0
    s = 'Punto fijo';
elseif c == -1
    s = 'Supresión parcial';
elseif c == 1
    s = 'Ciclo límite (periodo 1)';
elseif c <= P.n_max_per
    s = sprintf('Periodo %d', c);
elseif c == P.n_max_per + 1
    s = 'Cuasiperiódico';
else
    s = 'Caótico';
end
end
