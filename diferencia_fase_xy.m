function [dfase, PLV] = diferencia_fase_xy(xa, ya, xb, yb, P)
% Diferencia de fase entre los láseres a y b con phi = arctan(y/x).
%
% Cada láser describe una curva cerrada en su plano (x, y) (retrato de
% fase). Su fase es el ángulo del punto (x, y) visto desde el centro de
% esa curva:
%   1) se centra y se escala cada variable:
%        u = (X - <X>) / std(X),   v = (y - <y>) / std(y)
%      con X = ln(x) si P.fase_log es true, o X = x si es false.
%      Sin escalar, como x es ~1000 veces mayor que y, el ángulo quedaría
%      casi siempre en 0 o en pi. Con ln(x) la órbita se "redondea": x tiene
%      pulsos ~40 veces mayores que su nivel medio y, en escala lineal, el
%      ángulo avanza a saltos (PLV ~ 0.65); con ln(x) avanza de forma más
%      uniforme (PLV ~ 0.91).
%   2) phi(t) = atan2(v, u). Es arctan(v/u), pero atan2 conserva el
%      cuadrante y da la fase completa en (-pi, pi].
%   3) La órbita gira en sentido horario, así que atan2 DISMINUYE con el
%      tiempo; se cambia el signo para que la fase avance (si no, dfase
%      sale con el signo invertido).
%   4) Diferencia de fase media (promedio circular, sin saltos de 2*pi):
%        dfase = angle( < e^{ i (phi_a - phi_b) } > )
%        PLV   = |      < e^{ i (phi_a - phi_b) } > |   (1 = desfase constante)

fa = fase_xy(xa, ya, P);
fb = fase_xy(xb, yb, P);
z = mean(exp(1i * (fa - fb)));
dfase = angle(z);
PLV = abs(z);
end

function phi = fase_xy(x, y, P)
x = x(:);  y = y(:);
if P.fase_log
    x = log(max(x, 1e-12 * max(abs(x))));
end
u = (x - mean(x)) / std(x);
v = (y - mean(y)) / std(y);
phi = atan2(v, u);
% sentido de giro: la fase debe avanzar con el tiempo
if mean(angle(exp(1i * diff(phi)))) < 0
    phi = -phi;
end
end
