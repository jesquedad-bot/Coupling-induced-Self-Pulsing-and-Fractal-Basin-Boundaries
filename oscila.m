function [s, sigma] = oscila(xe, P)
% Devuelve true si la parte estacionaria xe presenta oscilación sostenida,
% y false si el láser está en (o convergiendo a) un estado estacionario.
% También devuelve la tasa de decaimiento sigma de la envolvente.
%
% Se considera que NO oscila (supresión) si se cumple cualquiera de:
%   a) amplitud pico a pico de la ventana <= P.umbral_A
%   b) no hay al menos 3 máximos sobre el piso numérico (sigma = NaN)
%   c) decaimiento fuerte: sigma*T <= -P.decaimiento_max
%      (la envolvente pierde más de un factor exp(P.decaimiento_max))
%   d) [NUEVO rev. 4] decaimiento lento pero limpio: sigma*T <= -P.decaimiento_claro,
%      el ajuste exponencial es bueno (r2 >= P.r2_min) y la envolvente NO se
%      aplana al final (res_fin <= P.res_fin_max).
%      Antes, una oscilación que se apagaba lentamente (sigma ~ -1300 1/s con
%      una ventana de ~2 ms) pasaba como "oscila": su fase, su espectro y su
%      Lyapunov se calculaban como si fuera un ciclo límite.
% T es la duración de la parte estacionaria.

[sigma, r2, res_fin] = decaimiento(xe, P);
T = numel(xe) * P.dt;                            % duración de la parte estacionaria

if (max(xe) - min(xe)) <= P.umbral_A || isnan(sigma)
    s = false;
    return
end

decae_fuerte = sigma * T <= -P.decaimiento_max;
decae_limpio = sigma * T <= -P.decaimiento_claro && r2 >= P.r2_min && ...
               res_fin <= P.res_fin_max;

s = ~(decae_fuerte || decae_limpio);
end
