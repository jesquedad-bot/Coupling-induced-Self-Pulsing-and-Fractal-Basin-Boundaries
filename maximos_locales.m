function [valores, indices] = maximos_locales(x)
% Máximos locales de un vector columna, refinados con una parábola que pasa
% por el punto máximo y sus dos vecinos. El refinamiento elimina la
% fluctuación artificial de los máximos debida al muestreo discreto.
% 'indices' es fraccionario (posición del vértice de la parábola).

x = x(:);
d = diff(x);
i = find(d(1:end-1) > 0 & d(2:end) <= 0) + 1;

y1 = x(i-1);
y2 = x(i);
y3 = x(i+1);
delta = 0.5 * (y1 - y3) ./ (y1 - 2*y2 + y3);     % desplazamiento del vértice

valores = y2 - 0.25 * (y1 - y3) .* delta;
indices = i + delta;
end
