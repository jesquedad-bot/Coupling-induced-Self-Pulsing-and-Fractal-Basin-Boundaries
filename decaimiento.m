function [sigma, r2, res_fin] = decaimiento(xe, P)
% Tasa de decaimiento sigma (1/s) de la envolvente de las oscilaciones en
% la parte estacionaria xe.
%
% Cerca de un punto fijo estable la dinámica es lineal y
%   x(t) - x* ~ e^(sigma t) cos(2 pi f t),
% así que, cuando la oscilación decae, sigma aproxima Re(lambda) del par de
% eigenvalores dominante del punto fijo. Cuando la oscilación es sostenida
% (ciclo límite), sigma ~ 0 es la tasa de la envolvente del ciclo, NO la
% Re(lambda) del punto fijo (que en ese caso es inestable).
%   sigma < 0  ->  el láser converge al punto fijo (supresión de oscilación)
%   sigma ~ 0  ->  oscilación sostenida
%   sigma > 0  ->  envolvente creciente o modulada; no es una tasa física
% Devuelve NaN si la serie ya no tiene máximos que ajustar (convergencia total).
%
% Salidas adicionales [NUEVO rev. 4], para saber si el decaimiento es una
% exponencial limpia hacia el punto fijo:
%   r2      : coeficiente de determinación del ajuste de ln(envolvente)
%   res_fin : residuo medio |ln env - ajuste| en el último 20 % de los
%             máximos. Si la envolvente se aplana al final (se acerca a un
%             ciclo límite en lugar de a un punto fijo), res_fin crece.

r2 = NaN;
res_fin = NaN;

x_final = mean(parte_final(xe, P));             % estimación del estado final x*
[vmax, imax] = maximos_locales(xe);
envolvente = vmax - x_final;

% Solo se ajustan los máximos por encima del piso numérico
validos = envolvente > 1e-10 * max(abs(xe));
if nnz(validos) < 3
    sigma = NaN;
    return
end

% Pendiente de ln(envolvente) contra el tiempo
t  = (imax(validos) - 1) * P.dt;
le = log(envolvente(validos));
p  = polyfit(t, le, 1);
sigma = p(1);

% Calidad del ajuste
res = le - polyval(p, t);
sst = sum((le - mean(le)).^2);
if sst > 0
    r2 = 1 - sum(res.^2) / sst;
end
nf = max(1, round(0.2 * numel(res)));
res_fin = mean(abs(res(end-nf+1:end)));
end
