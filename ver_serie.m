% Diagnóstico de UN valor de k: vuelve a simular la serie (idéntica a la
% analizada, porque usa las mismas condiciones iniciales) y muestra cómo
% quedó clasificado cada láser.
%
% Uso: cambia k_ver y ejecuta  ver_serie

k_ver = 0.41;                                       % <-- valor de k a revisar

P = parametros();
[~, n] = min(abs(P.k - k_ver));
j = P.j(n);
fprintf('\nk = %.4f (j = %d). Simulando...\n', P.k(n), j);

figure('Name', sprintf('Diagnóstico k = %.4f', P.k(n)));
for L = 1:3
    [x, lam] = leer_serie(L, j, P);
    t  = (0:numel(x)-1)' * P.dt;
    xe = parte_estacionaria(x, P);
    T  = numel(xe) * P.dt;
    [sigma, r2, res_fin] = decaimiento(xe, P);
    osc = oscila(xe, P);
    xf  = parte_final(xe, P);

    if osc, tipo = 'oscila'; else, tipo = 'NO oscila (supresión)'; end
    fprintf('EDFL%d: %s | A_final = %.3g | sigma = %.0f 1/s | sigma*T = %.2f | r2 = %.3f\n', ...
            L, tipo, max(xf) - min(xf), sigma, sigma*T, r2);

    % Serie completa
    subplot(3,2,2*L-1);
    plot(t*1e3, x, 'Color', P.col(L,:));
    ylabel(sprintf('EDFL%d', L));
    if L == 1, title('Serie completa'); end
    if L == 3, xlabel('t (ms)'); end

    % Altura de los pulsos (sección de Poincaré) en la parte estacionaria
    subplot(3,2,2*L);
    v = pulsos(xe);
    plot(v, '.', 'Color', P.col(L,:));
    if L == 1, title('Altura de pulsos (parte estacionaria)'); end
    if L == 3, xlabel('pulso #'); end
end
fprintf('lambda_max del sistema = %.1f 1/s\n', lam);
guardar_fig(gcf, sprintf('ver_serie_k%.4f', P.k(n)), P);
