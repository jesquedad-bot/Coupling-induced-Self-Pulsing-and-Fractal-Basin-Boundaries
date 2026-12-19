function xf = parte_final(xe, P)
% [NUEVO] Devuelve el tramo final de la parte estacionaria xe (la fracción
% P.frac_final). Ahí se mide el estado al que llegó el sistema: amplitud,
% error de sincronización y valor estacionario.

n  = numel(xe);
i0 = max(1, round((1 - P.frac_final) * n) + 1);
xf = xe(i0:end);
end
