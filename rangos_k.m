function r = rangos_k(k, mascara)
% [NUEVO] Intervalos contiguos de k donde mascara es true.
% Devuelve una matriz de N x 2 con [k_inicio, k_fin] de cada intervalo.

mascara = mascara(:)';
k = k(:)';
d = diff([false mascara false]);
ini = find(d == 1);
fin = find(d == -1) - 1;
r = [k(ini)' k(fin)'];
end
