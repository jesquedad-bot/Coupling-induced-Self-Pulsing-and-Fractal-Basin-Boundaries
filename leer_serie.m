function [x, lam] = leer_serie(laser, j, P)
% Serie temporal COMPLETA del láser 'laser' (1, 2 o 3) para el índice j.
% - Si existe el archivo xxplotL_j.dat en P.carpeta, se lee (última
%   columna, como antes).
% - Si no existe, se SIMULA con las mismas condiciones iniciales de
%   simular_y_analizar.m, así que es la misma serie que se analizó.
% lam es el máximo exponente de Lyapunov del sistema (solo cuando se simula).
% Se guarda en memoria la última simulación para no repetirla al pedir
% los otros dos láseres del mismo j.

persistent j_cache X_cache lam_cache

lam = NaN;
nombre = fullfile(P.carpeta, sprintf('xxplot%d_%d.dat', laser, j));
if exist(nombre, 'file')
    datos = load(nombre);
    x = datos(:, end);
    return
end

if isempty(j_cache) || j_cache ~= j
    CI = condiciones_iniciales(P);
    kval = j * 1e-4;
    i = find(P.j == j, 1);
    if ~isempty(i), kval = P.k(i); end
    [X_cache, lam_cache] = simular_lote(kval, CI(j, :), P, true);
    j_cache = j;
end
x   = X_cache(:, 2*laser - 1, 1);           % intensidad x del láser
lam = lam_cache;
end
