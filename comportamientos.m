% Una figura por cada comportamiento dinámico encontrado, con tres paneles
% para el láser P.laser:
%   (a) Serie temporal x(t).
%   (b) Sección de Poincaré: se toma el plano dx/dt = 0 (cada máximo de x)
%       y se grafica cada máximo contra el siguiente, x_{n+1} contra x_n
%       (mapa de retorno). Periodo 1 -> un punto sobre la diagonal;
%       periodo n -> n puntos; cuasiperiódico -> una curva cerrada;
%       caos -> una nube. En el punto fijo los máximos del transitorio
%       caen hacia el punto fijo.
%       (No se usa y en los máximos porque en dx/dt = 0 siempre vale
%       y ~ b/a = 0.112: ese plano no distingue nada.)
%   (c) Retrato de fase: y contra x.
% Se elige un solo valor de k por comportamiento. Para mostrar la
% coexistencia, se busca que el punto fijo y la oscilación estén en el
% MISMO k (misma k, distinta condición inicial). Si no se logra, se usa el
% k más cercano. Las series se vuelven a simular (idénticas).

load('resultados.mat');
L  = P.laser;
CI = condiciones_iniciales(P);

tipos = setdiff(unique(din)', -1);
rep_k  = zeros(size(tipos));      % índice de k representativo
rep_ci = zeros(size(tipos));      % índice cuya condición inicial se usa

% Punto fijo: de preferencia donde también hay oscilación (k > 0.1)
k_pf = NaN;
if any(tipos == 0)
    cand = find(din == 0 & k(:) > 0.1);
    if isempty(cand), cand = find(din == 0); end
    i = find(tipos == 0);
    rep_k(i) = cand(ceil(end/2));
    rep_ci(i) = rep_k(i);
    k_pf = k(rep_k(i));
end
% Oscilaciones: la condición inicial de su k más cercano al del punto fijo
for i = find(tipos ~= 0)
    cand = find(din == tipos(i));
    if ~isnan(k_pf)
        [~, m] = min(abs(k(cand) - k_pf));
    else
        m = ceil(numel(cand)/2);
    end
    rep_ci(i) = cand(m);
    rep_k(i)  = cand(m);
end

% Se simula cada oscilación dos veces: en el k del punto fijo (con su propia
% condición inicial) y en su propio k. Se usa la primera si sigue siendo el
% mismo comportamiento.
ks  = P.k(rep_k)';
cis = CI(P.j(rep_ci), :);
osc_i = find(tipos ~= 0);
if ~isnan(k_pf) && ~isempty(osc_i)
    ks  = [ks; k_pf * ones(numel(osc_i), 1)];
    cis = [cis; CI(P.j(rep_ci(osc_i)), :)];
end
fprintf('\nSimulando %d series representativas...\n', numel(ks));
[Xr, lam_r] = simular_lote(ks, cis, P, true);
n0 = round(P.frac_transitorio * size(Xr,1));       % inicio de la parte estacionaria
t  = (0:size(Xr,1)-1)' * P.dt * 1e3;               % ms
k_usado = ks(1:numel(tipos));
for q = 1:numel(osc_i)
    s = numel(tipos) + q;
    if s <= size(Xr,3)
        xe = Xr(n0+1:end, 2*L-1, s);
        if oscila(xe, P) && periodo_pulsos(xe, P) == tipos(osc_i(q))
            Xr(:, :, osc_i(q)) = Xr(:, :, s);
            lam_r(osc_i(q))   = lam_r(s);
            k_usado(osc_i(q)) = ks(s);
        end
    end
end

for i = 1:numel(tipos)
    x = Xr(:, 2*L-1, i);
    y = Xr(:, 2*L,   i);
    nombre = nombre_comportamiento(tipos(i), P);
    fprintf('  %-26s: k = %.4f, lambda = %.1f 1/s\n', nombre, k_usado(i), lam_r(i));

    if tipos(i) == 0
        it  = 1:numel(x);                          % serie completa (transitorio incluido)
        vm  = maximos_locales(x);
        tit = 'transitorio hacia el punto fijo';
    else
        nver = min(numel(x) - n0, round(0.5e-3 / P.dt));   % ~0.5 ms
        it  = numel(x) - nver + 1 : numel(x);
        vm  = maximos_locales(x(n0+1:end));
        tit = 'parte estacionaria';
    end
    lim = [0, 1.05 * max(x(it))];

    figure('Name', sprintf('%s (k = %.4f)', nombre, k_usado(i)), ...
           'Position', [100 100 1200 380]);

    subplot(1,3,1);
    plot(t(it), x(it), 'Color', P.col(L,:));
    xlabel('t (ms)');
    ylabel(sprintf('x_%d (u.a.)', L));
    title(sprintf('(a) %s, k = %.4f', nombre, k_usado(i)));
    box on

    subplot(1,3,2);
    hold on; box on
    plot(lim, lim, ':', 'Color', [0.6 0.6 0.6]);           % diagonal x_{n+1} = x_n
    if tipos(i) == 0
        plot(vm(1:end-1), vm(2:end), '.', 'Color', [0.5 0.5 0.5], 'MarkerSize', 10);
        plot(x(end), x(end), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
        legend('x_{n+1} = x_n', 'máximos del transitorio', 'punto fijo', 'Location', 'northwest');
    else
        plot(vm(1:end-1), vm(2:end), '.', 'Color', P.col(L,:), 'MarkerSize', 14);
        legend('x_{n+1} = x_n', 'máximos', 'Location', 'northwest');
    end
    xlim(lim); ylim(lim);
    axis square
    xlabel(sprintf('x_%d máximo n', L));
    ylabel(sprintf('x_%d máximo n+1', L));
    title('(b) Sección de Poincaré (dx/dt = 0)');

    subplot(1,3,3);
    hold on; box on
    plot(x(it), y(it), 'Color', P.col(L,:));
    if tipos(i) == 0
        plot(x(end), y(end), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
    end
    xlabel(sprintf('x_%d (u.a.)', L));
    ylabel(sprintf('y_%d (u.a.)', L));
    title(sprintf('(c) Retrato de fase (%s)', tit));

    if tipos(i) == 0
        etiqueta = 'punto_fijo';
    elseif tipos(i) <= P.n_max_per
        etiqueta = sprintf('periodo%d', tipos(i));
    elseif tipos(i) == P.n_max_per + 1
        etiqueta = 'cuasiperiodico';
    else
        etiqueta = 'caotico';
    end
    guardar_fig(gcf, ['serie_' etiqueta], P);
end
