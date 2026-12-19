% Gráficas del barrido en k a partir de resultados.mat (lo llama
% simular_y_analizar.m al terminar; también se puede ejecutar solo).
%   Fig. bifurcacion          : máximos locales de x de cada láser contra k
%   Fig. bifurcacion_coexistencia : el mismo diagrama con las dos ramas
%                               estables superpuestas: el ciclo límite (de
%                               barrido_continuacion.mat) y el punto fijo
%                               (de punto_fijo_edfl). Muestra la biestabilidad:
%                               las dos ramas existen en los mismos valores de k.
%   Fig. lyapunov_dinamica    : lambda_max contra k y comportamiento dinámico
%   Fig. amplitud_frecuencia  : amplitud final y frecuencia principal contra k
%   Fig. sincronizacion       : error de sincronización y PLV de cada pareja
% En consola: intervalos de k de cada comportamiento y fracción de
% condiciones iniciales que terminan en el punto fijo.

R = load('resultados.mat');
P = R.P;
k = R.k(:);
nom_las = {'EDFL1', 'EDFL2', 'EDFL3'};
nom_par = {'1-2', '2-3', '3-1'};
col_par = [0.85 0.33 0.10; 0.49 0.18 0.56; 0.47 0.67 0.19];

%% Resumen en consola
fprintf('\n===== RESUMEN DEL BARRIDO (%d valores de k, 2^%d pasos) =====\n', ...
        numel(k), round(log2(P.nstep)));
codigos = unique(R.din)';
for c = codigos
    m = R.din(:) == c;
    r = rangos_k(k, m);
    fprintf('%-26s: %5d valores de k (%5.1f %%)', nombre_comportamiento(c, P), nnz(m), 100*mean(m));
    if size(r,1) <= 6
        fprintf('  intervalos: %s', mat2str(round(r*1e4)/1e4));
    else
        fprintf('  en %d intervalos (de k = %.4f a %.4f)', size(r,1), r(1,1), r(end,2));
    end
    fprintf('\n');
end
osc = R.din(:) >= 1;
if any(osc)
    k_on = min(k(osc));
    fprintf('La oscilación aparece en k = %.4f\n', k_on);
    fprintf('Después de k = %.4f, el %.1f %% de las CI termina en el punto fijo\n', ...
            k_on, 100*mean(R.din(k > k_on) == 0));
end
fprintf('lambda_max: de %.0f a %.0f 1/s; k con lambda > %g 1/s: %d\n', ...
        min(R.lambda), max(R.lambda), P.umbral_caos, nnz(R.lambda > P.umbral_caos));

%% Diagrama de bifurcación
h = figure('Name', 'Diagrama de bifurcación', 'Position', [100 100 900 600]);
hold on; box on
hl = zeros(1,3);
for L = 1:3
    pp = R.picos(:, :, L);
    kk = repmat(k, 1, size(pp, 2));
    hl(L) = plot(kk(:), pp(:), '.', 'Color', P.col(L,:), 'MarkerSize', 4);
end
xlabel('k');
ylabel('máximos de x (u.a.)');
legend(hl, nom_las, 'Location', 'northwest');
title('Diagrama de bifurcación');
guardar_fig(h, 'bifurcacion', P);

%% Diagrama de bifurcación con las dos ramas estables (biestabilidad)
if exist('barrido_continuacion.mat', 'file')
    C = load('barrido_continuacion.mat');
    if ~isfield(C, 'Xmax')
        fprintf(['barrido_continuacion.mat es de una versión anterior (no tiene Xmax):\n' ...
                 'vuelve a correr barrido_continuacion para la figura de coexistencia.\n']);
    else
        h = figure('Name', 'Bifurcación y coexistencia', 'Position', [100 100 900 600]);
        hold on; box on
        % fondo: diagrama de una CI por k, en tono claro
        for L = 1:3
            pp = R.picos(:, :, L);
            kk = repmat(k, 1, size(pp, 2));
            plot(kk(:), pp(:), '.', 'Color', 0.5*P.col(L,:) + 0.5, 'MarkerSize', 4);
        end
        % rama del ciclo límite: cadena (2), k decreciente, solo donde oscila
        osc2 = C.Osc(:, 2);
        hc = zeros(1,3);
        for L = 1:3
            xm = C.Xmax(:, 2, L);
            xm(~osc2) = NaN;
            hc(L) = plot(C.kg, xm, '-', 'Color', P.col(L,:), 'LineWidth', 2);
        end
        % rama del punto fijo (estable en todo el rango; ver estabilidad_punto_fijo).
        % Convención: línea continua = rama estable. Las dos ramas aquí son
        % estables; el ciclo inestable que las separa (frontera de las cuencas)
        % no se puede obtener con simulación hacia adelante (requiere MatCont/AUTO).
        kf  = linspace(0, max(k), 501);
        Xfp = punto_fijo_edfl(kf);
        hf = zeros(1,3);
        for L = 1:3
            hf(L) = plot(kf, Xfp(:, 2*L-1), '-', 'Color', P.col(L,:), 'LineWidth', 1.2);
        end
        % borde inferior del ciclo
        if any(osc2)
            k_borde = min(C.kg(osc2));
            plot([k_borde k_borde], ylim, 'k:');
            text(k_borde, max(ylim)*0.95, sprintf('  k = %.3f', k_borde), 'FontSize', 9);
            fprintf('Rama del ciclo (continuación): existe desde k = %.3f hasta %.3f\n', k_borde, max(C.kg(osc2)));
        end
        xlabel('k');
        ylabel('máximos de x (u.a.)');
        legend([hc hf(1)], {'EDFL1: ciclo límite', 'EDFL2: ciclo límite', 'EDFL3: ciclo límite', ...
               'punto fijo estable (rama inferior)'}, 'Location', 'northwest');
        title('Ramas estables: ciclo límite (k > k_{borde}) y punto fijo (todo k)');
        guardar_fig(h, 'bifurcacion_coexistencia', P);
    end
end

%% Lyapunov y comportamiento dinámico
h = figure('Name', 'Lyapunov y comportamiento', 'Position', [100 100 900 650]);
subplot(2,1,1);
plot(k, R.lambda, 'k.', 'MarkerSize', 5);
hold on; box on
plot([min(k) max(k)], [0 0], 'r--');
xlabel('k');
ylabel('\lambda_{max} (s^{-1})');
title('Máximo exponente de Lyapunov');

subplot(2,1,2);
% eje vertical: -1 supresión parcial, 0 punto fijo, 1..n_max_per periodo n,
% n_max_per+1 cuasiperiódico, n_max_per+2 caótico
plot(k, R.din, 'b.', 'MarkerSize', 6);
box on
yt = [-1 0 1:P.n_max_per P.n_max_per+1 P.n_max_per+2];
etq = arrayfun(@(c) nombre_comportamiento(c, P), yt, 'UniformOutput', false);
set(gca, 'YTick', yt, 'YTickLabel', etq);
ylim([-1.5 P.n_max_per+2.5]);
xlabel('k');
title('Comportamiento dinámico (una condición inicial por k)');
guardar_fig(h, 'lyapunov_dinamica', P);

%% Amplitud y frecuencia
h = figure('Name', 'Amplitud y frecuencia', 'Position', [100 100 900 650]);
subplot(2,1,1);
hold on; box on
for L = 1:3
    plot(k, R.A(:,L), '.', 'Color', P.col(L,:), 'MarkerSize', 5);
end
xlabel('k');
ylabel('amplitud final de x (u.a.)');
legend(nom_las, 'Location', 'northwest');
title('Amplitud pico a pico en el tramo final');
subplot(2,1,2);
hold on; box on
for L = 1:3
    plot(k, R.f_pri(:,L)/1e3, '.', 'Color', P.col(L,:), 'MarkerSize', 5);
end
xlabel('k');
ylabel('frecuencia principal (kHz)');
legend(nom_las, 'Location', 'northwest');
title('Frecuencia del pico más alto del espectro (solo láseres que oscilan)');
guardar_fig(h, 'amplitud_frecuencia', P);

%% Sincronización
h = figure('Name', 'Sincronización', 'Position', [100 100 900 650]);
subplot(2,1,1);
hold on; box on
for p = 1:3
    plot(k, R.err(:,p), '.', 'Color', col_par(p,:), 'MarkerSize', 5);
end
xlabel('k');
ylabel('error de sincronización');
legend(nom_par, 'Location', 'northwest');
title(sprintf('Error de sincronización (%s)', P.tipo_error));
subplot(2,1,2);
hold on; box on
for p = 1:3
    plot(k, R.PLV(:,p), '.', 'Color', col_par(p,:), 'MarkerSize', 5);
end
ylim([0 1.05]);
xlabel('k');
ylabel('PLV');
legend(nom_par, 'Location', 'southeast');
title('Phase-locking value (1 = desfase constante)');
guardar_fig(h, 'sincronizacion', P);