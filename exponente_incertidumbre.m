% Exponente de incertidumbre de la frontera entre cuencas (Grebogi,
% McDonald, Ott y Yorke, Phys. Lett. A 99, 415, 1983).
%
% Idea: se toman condiciones iniciales al azar en el mismo corte que
% mapa_cuencas.m. Cada una se desplaza +eps y -eps en la variable var_a.
% Si alguna de las tres (centro, +eps, -eps) termina en un estado distinto
% a las otras, esa condición inicial es "incierta" a la escala eps.
% La fracción de inciertas escala como
%       f(eps) ~ eps^alfa
% y la dimensión de la frontera en el corte de 2 dimensiones es
%       D = 2 - alfa.
%   alfa ~ 1  (D ~ 1): frontera suave (una curva normal)
%   alfa < 1  (D > 1): frontera FRACTAL; cuanto más pequeño alfa, más
%                      entrelazadas están las cuencas y más difícil es
%                      predecir el estado final.
%
% [rev. artículo]
%   - N_ci = 1000 y 2^18 pasos (con 2^17 una CI cerca de la frontera puede
%     seguir en un transitorio largo y contarse en el estado equivocado).
%   - Barras de error binomiales sqrt(f(1-f)/N_ci) en cada f(eps).
%   - El ajuste usa solo eps <= eps_ajuste_max (el escalamiento vale para
%     eps pequeños) y reporta alfa con su error estándar.
%
% Uso: ajusta los parámetros de abajo (los mismos del corte de
% mapa_cuencas.m) y ejecuta  exponente_incertidumbre
% Tiempo: N_ci * (1 + 2*numel(eps_v)) simulaciones de n_pasos pasos
% (con N_ci = 1000 y 5 valores de eps: 11 000 simulaciones, del orden de una
% corrida completa de simular_y_analizar).

%% Parámetros
k_mapa  = 0.41;                                    % <-- valor de k (el del artículo)
var_a   = 1;      var_b = 3;                       % corte x1-x2, como en el mapa
rango_a = [0 104.4];  rango_b = [0 104.4];
base    = [50 0.056 50 0.056 50 0.056];
N_ci    = 1000;                                    % <-- condiciones iniciales al azar
eps_v   = [1 0.1 0.01 0.001 1e-4];                 % <-- desplazamientos (unidades de var_a)
eps_ajuste_max = 0.1;                              % <-- el ajuste usa eps <= este valor
n_pasos = 2^18;
umbral  = 1;                                       % amplitud final que separa ciclo y punto fijo
semilla = 31;

P = parametros();
if P.modo_rapido, N_ci = 40; n_pasos = 2^16; end
P.nstep = n_pasos;

% Condiciones iniciales al azar en el corte (lejos de los bordes del rango)
if exist('rng', 'builtin') || exist('rng', 'file')
    rng(semilla, 'twister');
else
    rand('twister', semilla);                      %#ok<RAND>
end
emax = max(eps_v);
ca = rango_a(1) + emax + (diff(rango_a) - 2*emax) * rand(N_ci, 1);
cb = rango_b(1) + diff(rango_b) * rand(N_ci, 1);
C0 = repmat(base, N_ci, 1);
C0(:, var_a) = ca;
C0(:, var_b) = cb;

% Todas las condiciones iniciales: centro y +-eps para cada eps
ne  = numel(eps_v);
CI  = C0;
for e = 1:ne
    Cm = C0;  Cm(:, var_a) = Cm(:, var_a) - eps_v(e);
    Cp = C0;  Cp(:, var_a) = Cp(:, var_a) + eps_v(e);
    CI = [CI; Cm; Cp];                             %#ok<AGROW>
end
Ntot = size(CI, 1);
fprintf('Simulando %d condiciones iniciales (k = %.4f, 2^%d pasos)...\n', ...
        Ntot, k_mapa, round(log2(n_pasos)));

% Estado final de cada una (true = ciclo límite)
ciclo = false(Ntot, 1);
t0 = tic;
for b = 1:P.lote:Ntot
    ids = b : min(b + P.lote - 1, Ntot);
    X = simular_lote(k_mapa * ones(numel(ids), 1), CI(ids, :), P);
    for m = 1:numel(ids)
        a = 0;
        for L = 1:3
            xf = parte_final(X(:, 2*L-1, m), P);
            a = max(a, max(xf) - min(xf));
        end
        ciclo(ids(m)) = a > umbral;
    end
    fprintf('  %d de %d (%.1f min)\n', ids(end), Ntot, toc(t0)/60);
end

% Fracción de inciertas para cada eps, con su error binomial
s0 = ciclo(1:N_ci);
f  = zeros(ne, 1);
for e = 1:ne
    sm = ciclo(N_ci*(2*e-1) + (1:N_ci));
    sp = ciclo(N_ci*(2*e)   + (1:N_ci));
    f(e) = mean(sm ~= s0 | sp ~= s0);
end
sf = sqrt(f .* (1 - f) / N_ci);
fprintf('\nFracción en el punto fijo (CI centrales): %.1f %%\n', 100*mean(~s0));
fprintf('\n   eps      f(eps)    error    inciertas\n');
for e = 1:ne
    fprintf('  %8.4g  %7.4f  %7.4f   %d de %d\n', eps_v(e), f(e), sf(e), round(f(e)*N_ci), N_ci);
end

% Ajuste log10 f = alfa log10 eps + c (eps pequeños, al menos 5 inciertas)
ok = (f(:) * N_ci >= 5) & (eps_v(:) <= eps_ajuste_max);
alfa = NaN;  s_alfa = NaN;  p = [NaN NaN];
if nnz(ok) >= 2
    [p, Sfit] = polyfit(log10(eps_v(ok))', log10(f(ok)), 1);
    alfa = p(1);
    if Sfit.df > 0
        Ri = inv(Sfit.R);
        C  = (Ri * Ri') * Sfit.normr^2 / Sfit.df;
        s_alfa = sqrt(C(1,1));
    end
    fprintf('\nAjuste con eps <= %g (%d puntos):\n', eps_ajuste_max, nnz(ok));
    fprintf('alfa = %.3f +- %.3f  ->  dimensión de la frontera en el corte D = 2 - alfa = %.3f +- %.3f\n', ...
            alfa, s_alfa, 2 - alfa, s_alfa);
    if alfa + 2*s_alfa < 1
        fprintf('-> alfa < 1 con más de 2 errores estándar: la frontera entre cuencas es FRACTAL.\n');
    elseif alfa > 0.9
        fprintf('-> alfa ~ 1: la frontera entre cuencas es suave.\n');
    else
        fprintf('-> resultado no concluyente; aumenta N_ci.\n');
    end
else
    fprintf('\nMuy pocas condiciones inciertas para ajustar; aumenta N_ci o usa eps más grandes.\n');
end
save(sprintf('incertidumbre_k%.4f.mat', k_mapa), 'eps_v', 'f', 'sf', 'alfa', 's_alfa', ...
     'N_ci', 'k_mapa', 'n_pasos', 'eps_ajuste_max');

% Figura (log-log; barras de error con errorbar en escala lineal y luego log)
h = figure('Name', 'Exponente de incertidumbre');
he = errorbar(eps_v, f, sf, 'ko');
try
    set(he, 'MarkerFaceColor', 'k');               % (en Octave no aplica; se ignora)
catch
end
set(gca, 'XScale', 'log', 'YScale', 'log');
hold on; box on
if ~isnan(alfa)
    ee = logspace(log10(min(eps_v(ok))), log10(max(eps_v(ok))), 50);
    plot(ee, 10.^polyval(p, log10(ee)), 'r-');
    legend('f(\epsilon)', sprintf('ajuste: \\alpha = %.2f \\pm %.2f, D = %.2f', alfa, s_alfa, 2 - alfa), ...
           'Location', 'southeast');
end
xlabel('\epsilon');
ylabel('fracción de condiciones iniciales inciertas f(\epsilon)');
title(sprintf('Exponente de incertidumbre, k = %.4f (N = %d)', k_mapa, N_ci));
guardar_fig(h, sprintf('exponente_incertidumbre_k%.4f', k_mapa), P);
