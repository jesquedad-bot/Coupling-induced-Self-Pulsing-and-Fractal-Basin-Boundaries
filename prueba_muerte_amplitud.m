% Cuatro pruebas numéricas para decidir si la supresión de la oscilación es
% MUERTE POR AMPLITUD (AD), según la definición de Saxena, Prasad y
% Ramaswamy (Phys. Rep. 2012) y Koseska, Volkov y Kurths (Phys. Rep. 2013):
% osciladores que oscilan por sí solos dejan de oscilar POR EFECTO del
% acoplamiento.
%
%   Prueba 1. Láseres desacoplados (k = 0): ¿cada láser oscila solo?
%             Si no oscilan solos, el acoplamiento no tiene una oscilación
%             que "matar".
%   Prueba 2. Estabilidad del punto fijo contra k (eigenvalores del
%             Jacobiano): en AD el punto fijo es inestable sin acoplamiento
%             (Re lambda > 0 en k = 0) y el acoplamiento lo estabiliza
%             (Re lambda < 0) en un intervalo de k; los cruces por cero son
%             bifurcaciones de Hopf que marcan los bordes de ese intervalo.
%   Prueba 3. Amplitud de la oscilación en el borde: en AD la amplitud del
%             ciclo cae a cero al acercarse al borde (Hopf supercrítica).
%   Prueba 4. Fracción de condiciones iniciales que terminan en el punto
%             fijo: dentro de la región de AD es el 100 %.
%   Además se indica si el punto fijo es homogéneo (todos los láseres en el
%   mismo valor: AD) o inhomogéneo (muerte por oscilación, OD).
%
% Requisitos: resultados.mat de una corrida de simular_y_analizar con
% P.nstep = 2^18 (de ahí salen las pruebas 3 y 4). Las pruebas 1 y 2 se
% calculan aquí.

R  = load('resultados.mat');
P  = parametros();
P.nstep = 2^18;
CI = condiciones_iniciales(P);
if R.P.nstep < 2^18
    warning(['resultados.mat es de una corrida corta (2^%d pasos): los transitorios ' ...
             'pueden contarse como oscilación. Usa una corrida de 2^18.'], round(log2(R.P.nstep)));
end
fprintf('\n===== PRUEBAS DE MUERTE POR AMPLITUD =====\n');

%% Prueba 1: láseres desacoplados (k = 0), varias condiciones iniciales
nci = 5;
[X0, lam0] = simular_lote(zeros(nci,1), CI(1:nci,:), P, true);
osc0 = false(nci, 3);
for m = 1:nci
    for L = 1:3
        osc0(m,L) = oscila(parte_estacionaria(X0(:, 2*L-1, m), P), P);
    end
end
c1 = any(osc0(:));
fprintf('\nPrueba 1 (k = 0, %d condiciones iniciales):\n', nci);
fprintf('  láseres que oscilan solos: %d de %d;  lambda = %.0f a %.0f 1/s\n', ...
        nnz(osc0), numel(osc0), min(lam0), max(lam0));

%% Prueba 2: estabilidad del punto fijo contra k
kg = linspace(0, max(R.k), 1001);
[~, re_fp] = punto_fijo_edfl(kg);
cruces = kg(find(diff(sign(re_fp)) ~= 0) + 1);
c2 = re_fp(1) > 0 && any(re_fp < 0);
fprintf('\nPrueba 2 (eigenvalores del punto fijo):\n');
fprintf('  Re(lambda) en k = 0: %.0f 1/s;  en todo el rango: de %.0f a %.0f 1/s\n', ...
        re_fp(1), min(re_fp), max(re_fp));
if isempty(cruces)
    fprintf('  Re(lambda) no cruza el cero: el punto fijo no cambia de estabilidad.\n');
else
    fprintf('  Re(lambda) cruza el cero (Hopf) en k = %s\n', mat2str(round(cruces*1e4)/1e4));
end

%% Prueba 3: amplitud de la oscilación cerca del borde
osc   = R.din >= 1;                                 % los tres láseres oscilan
A_osc = max(R.A, [], 2);
A_osc(~osc) = NaN;
c3 = false;
if any(osc)
    k_on  = min(R.k(osc));
    cerca = osc & R.k(:) <= k_on + 0.005;
    A_on  = median(A_osc(cerca));
    A_max = max(A_osc);
    c3 = A_on < 0.05 * A_max;
    fprintf('\nPrueba 3 (amplitud del ciclo en el borde):\n');
    fprintf('  la oscilación aparece en k = %.4f con amplitud %.2f (%.0f %% de la máxima, %.2f)\n', ...
            k_on, A_on, 100*A_on/A_max, A_max);
else
    k_on = NaN;
    fprintf('\nPrueba 3: no hay oscilación en ningún k.\n');
end

%% Prueba 4: fracción de condiciones iniciales en el punto fijo
% Intervalos de k con al menos n_min condiciones iniciales cada uno (con
% 10 000 valores de k, ancho = 0.01 y 100 condiciones iniciales por intervalo)
n_min  = 20;
ancho  = max(0.01, n_min * median(diff(R.k)));
bordes = 0 : ancho : max(R.k) + ancho;
centro = bordes(1:end-1) + ancho/2;
frac   = nan(size(centro));
for i = 1:numel(centro)
    en = R.k >= bordes(i) & R.k < bordes(i+1);
    if nnz(en) >= n_min                         % intervalos con pocos datos se ignoran
        frac(i) = mean(R.din(en) == 0);
    end
end
despues = centro > k_on + ancho;                    % donde ya existe la oscilación
c4 = any(frac(despues) == 1);
fd = frac(despues);  fd = fd(~isnan(fd));           % intervalos con datos después de k_on
fprintf('\nPrueba 4 usa intervalos de k de ancho %.3g (al menos %d condiciones iniciales cada uno)', ancho, n_min);
fprintf('\nPrueba 4 (fracción de condiciones iniciales en el punto fijo):\n');
fprintf('  antes de k = %.3f: %.0f %%;  después: de %.0f %% a %.0f %% (media %.0f %%)\n', ...
        k_on, 100*mean(R.din(R.k < k_on) == 0), 100*min(fd), 100*max(fd), 100*mean(fd));

%% Homogeneidad del punto fijo (AD frente a OD)
% En el anillo (rev. 10) P2 tiene el término +k*x3, que no se anula con
% x1 = x2 = x3: el punto fijo es inhomogéneo POR CONSTRUCCIÓN para k > 0,
% aunque sea la misma rama que el punto fijo de los láseres desacoplados
% (k = 0), seguida por continuación en punto_fijo_edfl.m. Por eso no basta
% con medir la inhomogeneidad: se compara el punto fijo de la simulación
% con esa rama. Si coinciden, es el estado estacionario original deformado
% por el acoplamiento asimétrico (AD); si no, es un estado estacionario
% NUEVO, distinto de esa rama (posible muerte por oscilación, OD).
pf  = R.din == 0;
hom = max(R.x_est(pf,:), [], 2) - min(R.x_est(pf,:), [], 2);
hom = hom ./ mean(R.x_est(pf,:), 2);
fprintf('\nPunto fijo: diferencia entre láseres / nivel medio = %.2g a %.2g -> %s\n', ...
        min(hom), max(hom), si_no(max(hom) < 1e-6, 'homogéneo', 'inhomogéneo'));
if any(pf)
    Xrama = punto_fijo_edfl(R.k(pf));
    dif_rama = max(abs(R.x_est(pf,:) - Xrama(:, [1 3 5])) ./ Xrama(:, [1 3 5]), [], 2);
    fprintf(['  diferencia con la rama de punto_fijo_edfl (continuada desde k = 0): ' ...
             'hasta %.2g -> %s\n'], max(dif_rama), ...
            si_no(max(dif_rama) < 1e-3, ['es la misma rama: la inhomogeneidad viene de la ' ...
                  'asimetría del acoplamiento, no de un estado nuevo (AD)'], ...
                  'hay puntos fijos FUERA de la rama: posible muerte por oscilación (OD)'));
end

%% Veredicto
pruebas = {'1. Los láseres oscilan solos (k = 0)', ...
           '2. El acoplamiento estabiliza el punto fijo', ...
           '3. La amplitud cae a cero en el borde', ...
           '4. Hay un intervalo de k donde el 100 % muere'};
ok = [c1 c2 c3 c4];
fprintf('\n----- VEREDICTO -----\n');
for i = 1:4
    fprintf('  %-46s: %s\n', pruebas{i}, si_no(ok(i), 'SÍ', 'NO'));
end
if all(ok)
    fprintf('  -> Se cumplen las cuatro condiciones: MUERTE POR AMPLITUD.\n');
else
    fprintf(['  -> No se cumplen todas las condiciones: NO es muerte por amplitud.\n' ...
             '     La supresión de la oscilación se debe a otro mecanismo (por ejemplo,\n' ...
             '     biestabilidad entre el punto fijo y el ciclo límite).\n']);
end

%% Figura con las cuatro pruebas
figure('Name', 'Pruebas de muerte por amplitud', 'Position', [100 100 1100 750]);

subplot(2,2,1);
t = (0:size(X0,1)-1)' * P.dt * 1e3;
hold on; box on
for L = 1:3
    plot(t, X0(:, 2*L-1, 1), 'Color', P.col(L,:));
end
xlabel('t (ms)');  ylabel('x (u.a.)');
xlim([0 min(5, t(end))]);
legend('EDFL1', 'EDFL2', 'EDFL3');
title(sprintf('Prueba 1: desacoplados (k = 0). ¿Oscilan solos? %s', si_no(c1, 'SÍ', 'NO')));

subplot(2,2,2);
plot(kg, re_fp, 'r-', 'LineWidth', 1.5);
hold on; box on
plot([0 max(kg)], [0 0], 'k--');
xlabel('k');  ylabel('Re(\lambda) del punto fijo (s^{-1})');
title(sprintf('Prueba 2: ¿el acoplamiento lo estabiliza? %s', si_no(c2, 'SÍ', 'NO')));

subplot(2,2,3);
hold on; box on
for L = 1:3
    a = R.A(:, L);  a(~osc) = NaN;
    plot(R.k, a, '.', 'Color', P.col(L,:), 'MarkerSize', 5);
end
if ~isnan(k_on), plot([k_on k_on], ylim, 'k:'); end
xlabel('k');  ylabel('amplitud de la oscilación (u.a.)');
title(sprintf('Prueba 3: ¿la amplitud cae a cero en el borde? %s', si_no(c3, 'SÍ', 'NO')));

subplot(2,2,4);
bar(centro, 100*frac, 1, 'FaceColor', [0.2 0.5 1], 'EdgeColor', 'none');
hold on; box on
plot([0 max(R.k)], [100 100], 'k--');
ylim([0 105]);
xlim([0 max(R.k)]);
xlabel('k');  ylabel('% de CI en el punto fijo');
title(sprintf('Prueba 4: ¿intervalo con 100 %% en el punto fijo? %s', si_no(c4, 'SÍ', 'NO')));
guardar_fig(gcf, 'pruebas_muerte_amplitud', P);
