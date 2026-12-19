function [v, tp] = pulsos(x)
% [NUEVO] Pulsos de la serie: UN máximo por ciclo de oscilación.
%   v  : altura de cada pulso (refinada con parábola)
%   tp : posición (índice fraccionario) de cada pulso
%
% Antes se tomaban todos los máximos locales por encima de la media. Si la
% señal tiene rizo numérico, cerca de la cresta aparecen varios máximos
% pegados y se cuentan como pulsos distintos: el periodo estimado se
% desploma y la fase avanza 2*pi de más. Aquí se divide la serie en ciclos
% (entre subidas consecutivas por la media) y se conserva solo el máximo
% más alto de cada ciclo.

x = x(:);
[v, tp] = maximos_locales(x);
xm  = mean(x);
sel = v > xm;
v   = v(sel);
tp  = tp(sel);

s  = x - xm;
ic = find(s(1:end-1) <= 0 & s(2:end) > 0);       % subidas por la media
if numel(ic) < 2 || isempty(v)
    return
end

% Ciclo al que pertenece cada máximo (0 = antes de la primera subida)
seg = interp1(ic, (1:numel(ic))', tp, 'previous');
seg(isnan(seg)) = 0;

% Máximo más alto de cada ciclo
[~, orden] = sort(v, 'descend');
[~, ia]    = unique(seg(orden), 'first');
quedan     = sort(orden(ia));
v  = v(quedan);
tp = tp(quedan);

% Se descartan "pulsos" diminutos producidos por rizo alrededor de la media
alto = v > xm + 0.1 * (median(v) - xm);
v  = v(alto);
tp = tp(alto);
end
