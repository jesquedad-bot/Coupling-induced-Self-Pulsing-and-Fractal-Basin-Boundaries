function e = error_sincronizacion(xa, ya, xb, yb, P)
% Error de sincronización entre los láseres a y b, promediado en el tiempo.
%   'euclidiana': err(t) = | sqrt( (xa - xb)^2 + (ya - yb)^2 ) |
%                 Es la distancia entre los dos láseres en el plano (x, y).
%                 Vale 0 solo si x_a = x_b  Y  y_a = y_b (sincronización
%                 completa).
%   'literal'   : err(t) = | sqrt( (xa - xb) + (ya^2 - yb^2) ) |
%                 Como abs(sqrt(z)) = sqrt(|z|), siempre es real. Ojo: puede
%                 valer 0 aunque los láseres sean distintos, si
%                 (xa - xb) = -(ya^2 - yb^2).
% Como x (~1 a 40) es mucho mayor que y (~0.01), en la euclidiana domina x.
% e = < err(t) > sobre el tramo que se pasa (el tramo final).

switch P.tipo_error
    case 'euclidiana'
        e = mean(abs(sqrt((xa - xb).^2 + (ya - yb).^2)));
    case 'literal'
        e = mean(abs(sqrt((xa - xb) + (ya.^2 - yb.^2))));
    otherwise
        error('P.tipo_error debe ser ''euclidiana'' o ''literal''');
end
end
