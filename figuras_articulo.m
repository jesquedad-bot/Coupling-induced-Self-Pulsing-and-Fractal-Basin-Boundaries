% FIGURAS DEL ARTÍCULO (en inglés, sin títulos internos, con paneles (a), (b)...)
%
% Genera en la carpeta P.carpeta_figuras ('figuras') las figuras 2 a 8 del
% artículo, con el nombre con que se citan en seccion_resultados.tex:
%   Figure2_steady_state.png          <- punto_fijo_edfl (se calcula aquí)
%   Figure3_bifurcation.png           <- resultados.mat + barrido_continuacion.mat
%   Figure4_continuation.png          <- barrido_continuacion.mat
%   Figure5_lyapunov.png              <- resultados.mat
%   Figure6_coexisting_attractors.png <- dos simulaciones cortas (se hacen aquí)
%   Figure7_AD_tests.png              <- resultados.mat + una simulación con k = 0
%   Figure8_basins_uncertainty.png    <- mapa_cuencas_k0.4100.mat + incertidumbre_k0.4100.mat
% (La Figura 1, la configuración del anillo, es figura_configuracion.pdf.)
%
% Requisitos: haber corrido antes simular_y_analizar, barrido_continuacion
% (versión que guarda Xmax), mapa_cuencas y exponente_incertidumbre con
% k = 0.41. Si falta algún .mat, esa figura se omite con un aviso.
% Uso: ejecutar  figuras_articulo  (tarda unos minutos por la Figura 6).

P = parametros();
col  = P.col;                                    % EDFL1 verde, EDFL2 azul, EDFL3 negro
nom  = {'EDFL1', 'EDFL2', 'EDFL3'};
fs   = 11;                                       % tamaño de letra
ancho_completo = 17;                             % cm (ancho de página de MDPI)
set(0, 'DefaultAxesFontSize', fs, 'DefaultTextFontSize', fs, ...
       'DefaultLineLineWidth', 1.2, 'DefaultAxesLineWidth', 0.8);

% función auxiliar para fijar el tamaño de cada figura en cm
tam = @(h, w, alto) set(h, 'Units', 'centimeters', 'Position', [2 2 w alto], ...
                         'PaperUnits', 'centimeters', 'PaperPosition', [0 0 w alto], ...
                         'PaperSize', [w alto], 'Color', 'w');

hay_res  = exist('resultados.mat', 'file') == 2;
hay_cont = exist('barrido_continuacion.mat', 'file') == 2;
if hay_res,  R = load('resultados.mat');            k = R.k(:); end
if hay_cont, C = load('barrido_continuacion.mat');  end

%% ===================== Figura 2: estado estacionario =====================
fprintf('\nFigura 2: estado estacionario y estabilidad...\n');
kg = linspace(0, 1, 1001);
[Xfp, re_fp, ~, f_modos] = punto_fijo_edfl(kg);
h = figure('Name', 'Figure 2');  tam(h, ancho_completo, 6.5);
ax = crear_ejes(1, 3, 1);  hold on; box on
for L = 1:3, plot(kg, Xfp(:, 2*L-1), '-', 'Color', col(L,:), 'LineWidth', 1.5); end
xlabel('k');  ylabel('x^*_j');  set(gca, 'XTick', 0:0.5:1);
legend(nom, 'Location', 'northwest', 'Box', 'off', 'FontSize', 9);
etiqueta_panel(ax, '(a)');
ax = crear_ejes(1, 3, 2);  hold on; box on
plot(kg, re_fp, 'r-', 'LineWidth', 1.5);
plot([0 1], [0 0], 'k--');
xlabel('k');  ylabel('Re \lambda (s^{-1})');  set(gca, 'XTick', 0:0.5:1);
ylim([min(re_fp)*1.1, 200]);
etiqueta_panel(ax, '(b)');
ax = crear_ejes(1, 3, 3);  hold on; box on
plot(kg, f_modos/1e3, '-', 'LineWidth', 1.5);
xlabel('k');  ylabel('Im \lambda / 2\pi (kHz)');  set(gca, 'XTick', 0:0.5:1);
legend('mode 1', 'mode 2', 'mode 3', 'Location', 'northwest', 'Box', 'off', 'FontSize', 9);
etiqueta_panel(ax, '(c)');
guardar_fig(h, 'Figure2_steady_state', P);

%% ===================== Figura 3: bifurcación y coexistencia =====================
if hay_res && hay_cont && isfield(C, 'Xmax')
    fprintf('Figura 3: diagrama de bifurcación con las ramas estables...\n');
    h = figure('Name', 'Figure 3');  tam(h, ancho_completo, 10);
    ax = crear_ejes(1, 1, 1); hold on; box on
    for L = 1:3
        pp = R.picos(:, :, L);
        kk = repmat(k, 1, size(pp, 2));
        plot(kk(:), pp(:), '.', 'Color', 0.45*col(L,:) + 0.55, 'MarkerSize', 3);
    end
    % ramas del ciclo límite: cadena 1 (k creciente desde k_ini) y cadena 2
    % (k decreciente desde k_baja); solo donde la oscilación se sostiene
    osc1 = C.Osc(:, 1);  osc2 = C.Osc(:, 2);
    hc = zeros(1,3);
    for L = 1:3
        xm2 = C.Xmax(:, 2, L);  xm2(~osc2) = NaN;
        xm1 = C.Xmax(:, 1, L);  xm1(~osc1) = NaN;
        hc(L) = plot(C.kg, xm2, '-', 'Color', col(L,:), 'LineWidth', 2.2);
        plot(C.kg, xm1, '-', 'Color', col(L,:), 'LineWidth', 2.2);
    end
    kf = linspace(0, 1, 501);  Xf = punto_fijo_edfl(kf);
    for L = 1:3, plot(kf, Xf(:, 2*L-1), '-', 'Color', col(L,:), 'LineWidth', 1.2); end
    yl = ylim;  yl(1) = 0;  ylim(yl);
    if any(osc2)
        k_borde = min(C.kg(osc2));
        plot([k_borde k_borde], yl, 'k:');
        fprintf('  borde inferior del ciclo (continuación): k = %.3f\n', k_borde);
    end
    if any(osc1)
        k_fin = max(C.kg(osc1));
        plot([k_fin k_fin], yl, 'k:');
        fprintf('  último k con ciclo (cadena 1, k creciente): k = %.3f\n', k_fin);
    end
    xlabel('k');  ylabel('maxima of x_j');
    legend(hc, nom, 'Location', 'northwest', 'Box', 'off');
    guardar_fig(h, 'Figure3_bifurcation', P);
else
    fprintf('Figura 3 omitida: faltan resultados.mat o barrido_continuacion.mat (versión con Xmax).\n');
end

%% ===================== Figura 4: continuación =====================
if hay_cont
    fprintf('Figura 4: continuación en k...\n');
    h = figure('Name', 'Figure 4');  tam(h, ancho_completo, 11);
    marca = {'^', 'v', 'o'};  cc = [0 0 1; 1 0 0; 0 0 0];
    ax = crear_ejes(2, 1, 1);  hold on; box on
    Ap = C.Amp;  Ap(Ap <= 0) = 1e-16;
    hh = zeros(1,3);
    for c = 1:3
        hh(c) = semilogy(C.kg, Ap(:,c), marca{c}, 'Color', cc(c,:), 'MarkerSize', 4);
        if isfield(C, 'Osc')
            nd = ~C.Osc(:,c) & ~isnan(C.Amp(:,c));
            semilogy(C.kg(nd), Ap(nd,c), marca{c}, 'Color', cc(c,:), ...
                     'MarkerFaceColor', cc(c,:), 'MarkerSize', 4);
        end
    end
    set(gca, 'YScale', 'log');
    ylabel('final amplitude');
    legend(hh, {'limit cycle, k increasing', 'limit cycle, k decreasing', ...
                'steady state, k increasing'}, 'Location', 'east', 'Box', 'off');
    etiqueta_panel(ax, '(a)');
    ax = crear_ejes(2, 1, 2);  hold on; box on
    for c = 1:3
        plot(C.kg, C.lam(:,c), marca{c}, 'Color', cc(c,:), 'MarkerSize', 4);
    end
    plot([min(C.kg) max(C.kg)], [0 0], 'k--');
    xlabel('k');  ylabel('\lambda_{max} (s^{-1})');
    etiqueta_panel(ax, '(b)');
    guardar_fig(h, 'Figure4_continuation', P);
else
    fprintf('Figura 4 omitida: falta barrido_continuacion.mat.\n');
end

%% ===================== Figura 5: Lyapunov y estado final =====================
if hay_res
    fprintf('Figura 5: exponente de Lyapunov y estado final...\n');
    h = figure('Name', 'Figure 5');  tam(h, ancho_completo, 10);
    ax = crear_ejes(2, 1, 1, 3.2);  hold on; box on
    lam_max_graf = 3000;                         % valores mayores se dibujan en el borde superior
    lam_g = R.lambda(:);
    arriba = lam_g > lam_max_graf;
    plot(k(~arriba), lam_g(~arriba), 'k.', 'MarkerSize', 4);
    plot(k(arriba), lam_max_graf*ones(nnz(arriba),1), 'r^', 'MarkerSize', 3, 'MarkerFaceColor', 'r');
    plot([0 1], [0 0], 'r--');
    ylim([min(lam_g)*1.05, lam_max_graf*1.08]);
    xlabel('k');  ylabel('\lambda_{max} (s^{-1})');
    fprintf('  Figura 5: %d valores de lambda > %d 1/s dibujados en el borde superior (máximo %.0f)\n', ...
            nnz(arriba), lam_max_graf, max(lam_g));
    etiqueta_panel(ax, '(a)');
    ax = crear_ejes(2, 1, 2, 3.2);  hold on; box on
    % estados presentes, con nombres en inglés
    codigos = unique(R.din(:))';
    etq = cell(size(codigos));
    for i = 1:numel(codigos)
        c = codigos(i);
        if c == 0,                       etq{i} = 'steady state';
        elseif c == -1,                  etq{i} = 'partial suppression';
        elseif c == 1,                   etq{i} = 'limit cycle';
        elseif c <= P.n_max_per,         etq{i} = sprintf('period %d', c);
        elseif c == P.n_max_per + 1,     etq{i} = 'quasiperiodic';
        else,                            etq{i} = 'chaotic';
        end
    end
    [~, pos] = ismember(R.din(:), codigos);
    plot(k, pos, 'b.', 'MarkerSize', 5);
    set(gca, 'YTick', 1:numel(codigos), 'YTickLabel', etq);
    ylim([0.5 numel(codigos) + 0.5]);
    xlabel('k');
    etiqueta_panel(ax, '(b)');
    guardar_fig(h, 'Figure5_lyapunov', P);
end

%% ===================== Figura 6: atractores coexistentes =====================
if hay_res
    fprintf('Figura 6: atractores coexistentes en el mismo k (2 simulaciones)...\n');
    CI = condiciones_iniciales(P);
    % k del punto fijo: el de en medio entre los que caen al punto fijo con k > 0.1
    % se busca un k de la zona biestable (k > 0.1), el más cercano a k_ref
    k_ref   = 0.5405;
    cand_pf = find(R.din(:) == 0 & k > 0.1);
    if isempty(cand_pf), cand_pf = find(R.din(:) == 0); end
    [~, ip] = sort(abs(k(cand_pf) - k_ref));  cand_pf = cand_pf(ip);
    cand_cl = find(R.din(:) == 1);
    if isempty(cand_pf) || isempty(cand_cl)
        fprintf('Figura 6 omitida: no hay punto fijo y ciclo en resultados.mat.\n');
    else
        i_pf = cand_pf(1);
        k6   = R.k(i_pf);
        % CI del ciclo: la de los k más cercanos que, simulada en k6, oscile
        [~, ord] = sort(abs(k(cand_cl) - k6));
        ord = cand_cl(ord(1:min(10, numel(ord))));
        S0  = [CI(R.P.j(i_pf), :); CI(R.P.j(ord), :)];
        Xs  = simular_lote(k6 * ones(size(S0,1), 1), S0, P, true);
        n0  = round(P.frac_transitorio * size(Xs, 1));
        i_cl = 0;
        for q = 2:size(Xs, 3)
            if oscila(Xs(n0+1:end, 1, q), P), i_cl = q; break; end
        end
        if i_cl == 0
            fprintf('Figura 6 omitida: ninguna CI candidata oscila en k = %.4f.\n', k6);
        else
            fprintf('  k = %.4f (ponerlo en el pie de la Figura 6)\n', k6);
            t = (0:size(Xs,1)-1)' * P.dt * 1e3;          % ms
            h = figure('Name', 'Figure 6');  tam(h, ancho_completo, 11);
            casos = [1 i_cl];  letras = {'(a)','(b)','(c)';'(d)','(e)','(f)'};
            for r = 1:2
                x = Xs(:, 1, casos(r));  y = Xs(:, 2, casos(r));
                if r == 1
                    it = t <= 4;                          % transitorio hacia el punto fijo
                    vm = maximos_locales(x);
                else
                    nver = min(numel(x) - n0, round(0.5e-3 / P.dt));
                    it = false(size(x));  it(end-nver+1:end) = true;
                    vm = maximos_locales(x(n0+1:end));
                end
                ax = crear_ejes(2, 3, 3*(r-1)+1);  box on
                plot(t(it), x(it), 'Color', col(1,:));
                ti = t(it);  xt = linspace(ti(1), ti(end), 3);
                set(gca, 'XTick', xt, 'XTickLabel', arrayfun(@(v) sprintf('%.2f', v), xt, 'UniformOutput', false));
                xlim([ti(1) ti(end)]);
                xlabel('t (ms)');  ylabel('x_1');
                etiqueta_panel(ax, letras{r,1});
                ax = crear_ejes(2, 3, 3*(r-1)+2);  hold on; box on
                lim = [0, 1.05 * max(vm)];
                plot(lim, lim, ':', 'Color', [0.6 0.6 0.6]);
                if r == 1
                    plot(vm(1:end-1), vm(2:end), '.', 'Color', [0.45 0.45 0.45], 'MarkerSize', 9);
                    plot(x(end), x(end), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
                else
                    plot(vm(1:end-1), vm(2:end), '.', 'Color', col(1,:), 'MarkerSize', 14);
                end
                xlim(lim); ylim(lim); axis square
                xlabel('x_{1,n}');  ylabel('x_{1,n+1}');
                etiqueta_panel(ax, letras{r,2});
                ax = crear_ejes(2, 3, 3*(r-1)+3);  hold on; box on
                plot(x(it), y(it), 'Color', col(1,:));
                if r == 1, plot(x(end), y(end), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6); end
                xlabel('x_1');  ylabel('y_1');
                etiqueta_panel(ax, letras{r,3});
            end
            guardar_fig(h, 'Figure6_coexisting_attractors', P);
        end
    end
end

%% ===================== Figura 7: pruebas de muerte por amplitud =====================
if hay_res
    fprintf('Figura 7: pruebas de muerte por amplitud...\n');
    CI = condiciones_iniciales(P);
    P7 = P;  P7.nstep = 2^18;
    X0 = simular_lote(0, CI(1,:), P7, true);
    t0 = (0:size(X0,1)-1)' * P7.dt * 1e3;
    osc = R.din(:) >= 1;
    h = figure('Name', 'Figure 7');  tam(h, ancho_completo, 12);
    ax = crear_ejes(2, 2, 1);  hold on; box on
    for L = 1:3, plot(t0, X0(:, 2*L-1, 1), 'Color', col(L,:)); end
    xlim([0 min(5, t0(end))]);
    xlabel('t (ms)');  ylabel('x_j');
    legend(nom, 'Box', 'off');
    etiqueta_panel(ax, '(a)');
    ax = crear_ejes(2, 2, 2);  hold on; box on
    plot(kg, re_fp, 'r-', 'LineWidth', 1.5);
    plot([0 1], [0 0], 'k--');
    ylim([min(re_fp)*1.1, 200]);
    xlabel('k');  ylabel('Re \lambda (s^{-1})');
    etiqueta_panel(ax, '(b)');
    ax = crear_ejes(2, 2, 3);  hold on; box on
    for L = 1:3
        a = R.A(:, L);  a(~osc) = NaN;
        plot(k, a, '.', 'Color', col(L,:), 'MarkerSize', 4);
    end
    if any(osc)
        k_on = min(k(osc));
        yl = ylim;  plot([k_on k_on], yl, 'k:');
    else
        k_on = NaN;
    end
    xlabel('k');  ylabel('oscillation amplitude');
    etiqueta_panel(ax, '(c)');
    ax = crear_ejes(2, 2, 4);  hold on; box on
    ancho  = max(0.01, 20 * median(diff(k)));
    bordes = 0 : ancho : max(k) + ancho;
    centro = bordes(1:end-1) + ancho/2;
    frac   = nan(size(centro));
    for i = 1:numel(centro)
        en = k >= bordes(i) & k < bordes(i+1);
        if nnz(en) >= 20, frac(i) = mean(R.din(en) == 0); end
    end
    bar(centro, 100*frac, 1, 'FaceColor', [0.2 0.5 1], 'EdgeColor', 'none');
    plot([0 max(k)], [100 100], 'k--');
    ylim([0 105]);  xlim([0 max(k)]);
    xlabel('k');  ylabel('ICs in steady state (%)');
    etiqueta_panel(ax, '(d)');
    guardar_fig(h, 'Figure7_AD_tests', P);
end

%% ===================== Figura 8: cuencas y exponente de incertidumbre =====================
fm = 'mapa_cuencas_k0.4100.mat';  fi = 'incertidumbre_k0.4100.mat';
if exist(fm, 'file') && exist(fi, 'file')
    fprintf('Figura 8: cuencas y exponente de incertidumbre...\n');
    M = load(fm);  U = load(fi);
    h = figure('Name', 'Figure 8');  tam(h, ancho_completo, 8.5);
    ax = crear_ejes(1, 2, 1);
    imagesc(M.va, M.vb, double(M.ciclo));
    set(gca, 'YDir', 'normal');
    colormap(ax, [0.2 0.5 1; 1 0.6 0.2]);           % azul = punto fijo, naranja = ciclo
    caxis([0 1]);  axis square
    xlabel('x_1(0)');  ylabel('x_2(0)');
    % colores: naranja = ciclo límite, azul = punto fijo (se indica en el pie de figura)
    etiqueta_panel(ax, '(a)');
    fprintf('  cuencas: %.1f %% al punto fijo\n', 100*M.frac_pf);

    ax = crear_ejes(1, 2, 2);  hold on; box on
    f  = U.f(:);  e = U.eps_v(:);  N = U.N_ci;
    if exist('robustez_incertidumbre_k0.4100.mat', 'file')
        Rb = load('robustez_incertidumbre_k0.4100.mat');      % caso base, N = 8000
        f = mean(Rb.R(1).inc, 1)';  e = Rb.eps_v(:);  N = Rb.R(1).N;
    end
    sf = sqrt(f .* (1 - f) / N);
    if isfield(U, 'eps_ajuste_max'), emax = U.eps_ajuste_max; else, emax = 0.1; end
    emin = 1e-3;
    ok = (f * N >= 5) & (e <= emax) & (e >= emin);
    he = errorbar(e, f, sf, 'ko');
    try, set(he, 'MarkerFaceColor', 'k'); catch, end
    set(gca, 'XScale', 'log', 'YScale', 'log');
    if nnz(ok) >= 2
        % ajuste ponderado con los errores binomiales
        sy  = sf(ok) ./ (f(ok) * log(10));
        A   = [log10(e(ok)), ones(nnz(ok), 1)];
        Cv  = inv(A' * diag(1 ./ sy.^2) * A);
        p   = (Cv * A' * diag(1 ./ sy.^2) * log10(f(ok)))';
        s_a = sqrt(Cv(1,1));
        ee = logspace(log10(min(e(ok))), log10(max(e(ok))), 50);
        plot(ee, 10.^polyval(p, log10(ee)), 'r-');
        legend('f(\epsilon)', sprintf('fit: \\alpha = %.2f \\pm %.2f', p(1), s_a), ...
               'Location', 'southeast', 'Box', 'off');
        fprintf('  alfa = %.3f +- %.3f, D = %.3f (N = %d, ajuste con eps <= %g)\n', ...
                p(1), s_a, 2 - p(1), N, emax);
    end
    xlabel('\epsilon');  ylabel('f(\epsilon)');
    etiqueta_panel(ax, '(b)');
    guardar_fig(h, 'Figure8_basins_uncertainty', P);
else
    fprintf('Figura 8 omitida: faltan %s o %s (corre mapa_cuencas y exponente_incertidumbre con k = 0.41).\n', fm, fi);
end

fprintf('\nListo. Figuras en la carpeta ''%s''.\n', P.carpeta_figuras);
