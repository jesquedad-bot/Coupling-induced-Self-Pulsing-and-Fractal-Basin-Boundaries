function [X, lam] = simular_lote(kk, S0, P, completa)
% Integra con RK4 de paso fijo P.tau (el mismo método de sprfft.m) el
% sistema de tres EDFL para un lote de valores de k a la vez.
%   kk  : nb x 1 valores de k
%   S0  : nb x 6 condiciones iniciales [x1 y1 x2 y2 x3 y3]
%   X   : Nw x 6 x nb, parte estacionaria de las 6 variables
%         [x1 y1 x2 y2 x3 y3] (x = intensidad, y = inversión de población),
%         1 de cada P.decim pasos  [CAMBIO rev. 9: antes solo x]
%   lam : nb x 1, máximo exponente de Lyapunov (1/s) por el método de
%         Benettin: se integra junto con el sistema un vector tangente v
%         (ecuaciones variacionales) y se renormaliza cada P.renorm pasos.
%         L(t) = sum( ln ||v|| ) acumulado en la parte estacionaria crece
%         como lambda*t. lambda es la PENDIENTE del ajuste lineal de L(t)
%         contra t (no L(T)/T): con pulsos angostos ln||v|| oscila mucho
%         dentro de cada periodo y el cociente L(T)/T depende de la fase en
%         la que termina la ventana (error de ~±500 1/s en ciclos límite).
%         lambda > 0 caos, lambda ~ 0 ciclo límite, lambda < 0 punto fijo.
%         Es un exponente del SISTEMA completo: uno por valor de k.
%   completa : (opcional) true para devolver en X la serie completa,
%              transitorio incluido (lo usa leer_serie.m). lambda siempre
%              se calcula solo sobre la parte estacionaria.

kk = kk(:);
nb = numel(kk);
h  = P.tau;
S  = S0;
V  = ones(nb, 6) / sqrt(6);                      % vector tangente inicial

n0  = round(P.frac_transitorio * P.nstep);       % fin del transitorio
n0  = P.renorm * round(n0 / P.renorm);           % múltiplo de P.renorm
if nargin < 4, completa = false; end
if completa
    ng = 0;                                      % se guarda desde el inicio
else
    ng = n0;                                     % se guarda solo la parte estacionaria
end
Nw  = floor((P.nstep - ng) / P.decim);
X   = zeros(Nw, 6, nb);

% Sumas para el ajuste lineal L(t) = lambda*t + c (en línea, sin guardar L).
% L guarda lo acumulado en las renormalizaciones; L + ln||v|| es el valor actual.
L  = zeros(nb, 1);
n  = 0;  St = 0;  Stt = 0;
SL = zeros(nb, 1);  StL = zeros(nb, 1);
for istep = 1:P.nstep
    [k1, l1] = edfl_rhs(S,            V,            kk);
    [k2, l2] = edfl_rhs(S + h/2*k1,   V + h/2*l1,   kk);
    [k3, l3] = edfl_rhs(S + h/2*k2,   V + h/2*l2,   kk);
    [k4, l4] = edfl_rhs(S + h*k3,     V + h*l3,     kk);
    S = S + h/6 * (k1 + 2*k2 + 2*k3 + k4);
    V = V + h/6 * (l1 + 2*l2 + 2*l3 + l4);

    % Ajuste lineal de L(t) = ln||v|| acumulado, con L evaluado en CADA
    % paso. [CAMBIO rev. 7] Antes L se evaluaba solo al renormalizar (cada
    % P.renorm pasos = 12.8 us); cuando el periodo del ciclo era múltiplo
    % de ese intervalo (k ~ 0.415: 51.2 us = 4 x 12.8; k ~ 0.91: 38.4 us =
    % 3 x 12.8) el muestreo quedaba en sincronía con el ciclo (aliasing) y
    % la pendiente salía sesgada (lambda de +-450 1/s en ciclos límite).
    if istep > n0
        nv  = sqrt(sum(V.^2, 2));
        Lt  = L + log(nv);
        t   = (istep - n0) * h;
        n   = n + 1;   St = St + t;   Stt = Stt + t^2;
        SL  = SL + Lt; StL = StL + t*Lt;
    end
    if mod(istep, P.renorm) == 0
        nv = sqrt(sum(V.^2, 2));
        if istep > n0
            L = L + log(nv);
        end
        V = V ./ nv;
    end

    if istep > ng && mod(istep - ng, P.decim) == 0
        X((istep - ng) / P.decim, :, :) = reshape(S', [1 6 nb]);
    end
end

lam = (n*StL - St*SL) / (n*Stt - St^2);
end
