% Análisis de estabilidad lineal del estado estacionario (emisión continua)
% contra k. Usa punto_fijo_edfl.m (Newton con continuación desde k = 0 y
% eigenvalores del Jacobiano analítico). No necesita resultados.mat.
%   (a) Intensidad del punto fijo de cada láser: con k > 0 el punto fijo es
%       inhomogéneo porque P2 tiene el término +k*x3.
%   (b) Re(lambda) del eigenvalor dominante: si es < 0 en todo el rango, el
%       punto fijo es estable para todo k (no hay bifurcación de Hopf).
%   (c) Frecuencias de los tres pares de eigenvalores (oscilaciones de
%       relajación amortiguadas alrededor del punto fijo).

P  = parametros();
kg = linspace(0, 1, 1001);
[Xfp, re_fp, f_fp, f_modos] = punto_fijo_edfl(kg);

cruces = kg(find(diff(sign(re_fp)) ~= 0) + 1);
[re_max, i_max] = max(re_fp);
fprintf('\n===== ESTABILIDAD DEL PUNTO FIJO (0 <= k <= 1) =====\n');
fprintf('Re(lambda) dominante: %.0f 1/s en k = 0; máximo %.0f 1/s en k = %.3f; %.0f 1/s en k = 1\n', ...
        re_fp(1), re_max, kg(i_max), re_fp(end));
if isempty(cruces)
    fprintf('Re(lambda) < 0 en todo el rango: el punto fijo es estable para todo k (sin Hopf).\n');
else
    fprintf('Re(lambda) cruza el cero en k = %s (bifurcaciones de Hopf)\n', mat2str(round(cruces*1e4)/1e4));
end
fprintf('Punto fijo en k = 0: x = [%.4f %.4f %.4f];  en k = 1: x = [%.4f %.4f %.4f]\n', ...
        Xfp(1, [1 3 5]), Xfp(end, [1 3 5]));
fprintf('Frecuencia de relajación en k = 0: %.2f kHz\n', f_fp(1)/1e3);
save('estabilidad_punto_fijo.mat', 'kg', 'Xfp', 're_fp', 'f_fp', 'f_modos');

h = figure('Name', 'Estabilidad del punto fijo', 'Position', [100 100 1200 400]);
subplot(1,3,1);
hold on; box on
for L = 1:3
    plot(kg, Xfp(:, 2*L-1), '-', 'Color', P.col(L,:), 'LineWidth', 1.5);
end
xlabel('k');  ylabel('x^* (u.a.)');
legend('EDFL1', 'EDFL2', 'EDFL3', 'Location', 'northwest');
title('(a) Punto fijo');

subplot(1,3,2);
plot(kg, re_fp, 'r-', 'LineWidth', 1.5);
hold on; box on
plot([0 1], [0 0], 'k--');
xlabel('k');  ylabel('Re(\lambda) dominante (s^{-1})');
title('(b) Estabilidad lineal');

subplot(1,3,3);
plot(kg, f_modos/1e3, '-', 'LineWidth', 1.5);
box on
xlabel('k');  ylabel('Im(\lambda)/2\pi (kHz)');
legend('modo 1', 'modo 2', 'modo 3', 'Location', 'northwest');
title('(c) Frecuencias de relajación');
guardar_fig(h, 'estabilidad_punto_fijo', P);
