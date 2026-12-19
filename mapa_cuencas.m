% Mapa de cuencas de atracción para un valor fijo de k.
%
% El espacio de condiciones iniciales tiene 6 dimensiones
% [x1 y1 x2 y2 x3 y3]. Se toma un CORTE de 2 dimensiones: se varían dos
% variables en una cuadrícula (ejes del mapa) y las otras cuatro se dejan
% fijas en los valores de base. Cada punto de la cuadrícula se simula y se
% colorea según el estado al que llega:
%   ciclo límite (autopulsación)  o  punto fijo (emisión continua).
%
% Uso: ajusta los parámetros de abajo y ejecuta  mapa_cuencas
% Tiempo: N_a * N_b simulaciones de n_pasos pasos. Con 60 x 60 y 2^17 pasos
% equivale a ~1800 simulaciones de 2^18 (una quinta parte de la corrida de
% 10 000 valores de k).

%% Parámetros del mapa
k_mapa  = 0.41;                   % <-- valor de k (el del artículo)
var_a   = 1;                      % <-- variable del eje horizontal (1 = x1, 2 = y1, 3 = x2, 4 = y2, 5 = x3, 6 = y3)
var_b   = 3;                      % <-- variable del eje vertical
rango_a = [0 104.4];              % <-- rango de var_a (el mismo de sprfft.m para x)
rango_b = [0 104.4];              % <-- rango de var_b (para y usa [0 0.112])
N_a     = 60;                     % <-- puntos de la cuadrícula en cada eje
N_b     = 60;
base    = [50 0.056 50 0.056 50 0.056];   % <-- valores fijos de las otras cuatro variables
n_pasos = 2^17;                   % <-- pasos de integración (2^17 = 13 ms)
umbral  = 1;                      % <-- amplitud final de x por encima de la cual se considera ciclo

nombres = {'x_1', 'y_1', 'x_2', 'y_2', 'x_3', 'y_3'};

P = parametros();
P.nstep = n_pasos;
if P.modo_rapido, N_a = 12; N_b = 12; n_pasos = 2^16; P.nstep = n_pasos; end

% Cuadrícula de condiciones iniciales
va = linspace(rango_a(1), rango_a(2), N_a);
vb = linspace(rango_b(1), rango_b(2), N_b);
[VA, VB] = meshgrid(va, vb);
Ntot = numel(VA);
CI = repmat(base, Ntot, 1);
CI(:, var_a) = VA(:);
CI(:, var_b) = VB(:);

% Simulación por lotes
ciclo = false(Ntot, 1);
Afin  = zeros(Ntot, 1);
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
        Afin(ids(m))  = a;
        ciclo(ids(m)) = a > umbral;
    end
    fprintf('  %d de %d condiciones iniciales (%.1f min)\n', ids(end), Ntot, toc(t0)/60);
end
ciclo = reshape(ciclo, N_b, N_a);
Afin  = reshape(Afin,  N_b, N_a);
frac_pf = 1 - mean(ciclo(:));
fprintf('\nk = %.4f: %.1f %% de las condiciones iniciales del corte terminan en el punto fijo\n', ...
        k_mapa, 100*frac_pf);
fprintf('Amplitud final: ciclo %.1f a %.1f;  punto fijo hasta %.2g\n', ...
        min(Afin(ciclo)), max(Afin(ciclo)), max([Afin(~ciclo); 0]));

save(sprintf('mapa_cuencas_k%.4f.mat', k_mapa), 'k_mapa', 'var_a', 'var_b', 'va', 'vb', ...
     'base', 'ciclo', 'Afin', 'frac_pf');

% Figura
figure('Name', sprintf('Mapa de cuencas k = %.4f', k_mapa));
imagesc(va, vb, double(ciclo));
set(gca, 'YDir', 'normal');
colormap([0.2 0.5 1; 1 0.6 0.2]);               % azul = punto fijo, naranja = ciclo
caxis([0 1]);
axis square
xlabel(sprintf('%s inicial', nombres{var_a}));
ylabel(sprintf('%s inicial', nombres{var_b}));
otras = setdiff(1:6, [var_a var_b]);
texto = strjoin(arrayfun(@(i) sprintf('%s = %.3g', nombres{i}, base(i)), otras, ...
                'UniformOutput', false), ', ');
title(sprintf('Cuencas, k = %.4f (punto fijo: %.1f %%) | fijas: %s', k_mapa, 100*frac_pf, texto));
hold on
h1 = patch(NaN, NaN, [1 0.6 0.2]);
h2 = patch(NaN, NaN, [0.2 0.5 1]);
legend([h1 h2], {'ciclo límite', 'punto fijo'}, 'Location', 'northeastoutside');
guardar_fig(gcf, sprintf('mapa_cuencas_k%.4f', k_mapa), P);
