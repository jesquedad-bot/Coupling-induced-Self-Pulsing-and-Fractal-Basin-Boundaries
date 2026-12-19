% Barrido por continuación en k: se sigue cada estado variando k poco a
% poco y usando como condición inicial de cada k el estado final del k
% anterior (barrido "adiabático"). Así se sigue una misma rama (ciclo
% límite o punto fijo) a lo largo de todo el rango, sin que el azar de las
% condiciones iniciales decida a cuál cae el sistema.
%
% Se corren tres cadenas a la vez:
%   (1) Ciclo límite, k creciente: empieza en el ciclo en k = k_ini y sube.
%   (2) Ciclo límite, k decreciente: empieza en el ciclo en k = 1 y baja.
%   (3) Punto fijo, k creciente: empieza en el punto fijo (con una pequeña
%       perturbación) en k = k_min y sube.
%
% Cómo se lee:
%   - Si existiera una VENTANA de muerte por amplitud, las cadenas (1) y (2)
%     caerían a amplitud cero al entrar en ella: el ciclo dejaría de existir
%     o de ser estable en ese intervalo de k.
%   - Si las cadenas (1) y (2) se mantienen en el ciclo en todo el rango y
%     la (3) en el punto fijo, los dos estados coexisten para todo k y la
%     supresión depende solo de la condición inicial (biestabilidad).
%   - Donde la cadena (2) cae al punto fijo al bajar k, ahí deja de existir
%     el ciclo límite (el borde inferior de la autopulsación).
% Nota sobre lambda: con n_cont = 2^15 pasos por k la ventana de ajuste dura
% 1.6 ms y, en la cadena (3), los modos rápidos aún no se han apagado: su
% lambda sale más negativa que Re(lambda) del punto fijo (p. ej. -2418 contra
% -1518 1/s en k = 0.41). Sirve para identificar el estado; para reportar la
% estabilidad del punto fijo usa estabilidad_punto_fijo.m.

P = parametros();
k_min  = 0.03;                      % <-- inicio del barrido
k_ini  = 0.10;                      % <-- k donde arranca la cadena (1); debe haber ciclo ahí
dk     = 0.005;                     % <-- paso en k (más pequeño = más fino y más lento)
n_cont = 2^15;                      % <-- pasos de integración por cada valor de k
if P.modo_rapido, dk = 0.05; end
kg     = k_min : dk : 1;
Nk     = numel(kg);

Pc = P;
Pc.nstep = n_cont;
CI = condiciones_iniciales(P);

% Estados iniciales en el ciclo límite: se prueban varias condiciones
% iniciales y se toma una que termine oscilando
fprintf('Buscando estados iniciales en el ciclo límite...\n');
Pi = P;  Pi.nstep = 2^17;
nb = 8;
i1 = find(kg >= k_ini, 1);            % índice donde arranca la cadena (1)
[Xi, ~] = simular_lote([kg(i1)*ones(nb,1); kg(end)*ones(nb,1)], [CI(1:nb,:); CI(1:nb,:)], Pi);
S_cic = nan(2, 6);
for c = 1:2
    for m = (c-1)*nb + (1:nb)
        if oscila(Xi(:, 1, m), Pi)
            S_cic(c, :) = Xi(end, :, m);
            break
        end
    end
end
if any(isnan(S_cic(:)))
    error('No encontré un estado oscilante inicial; prueba con otro k_ini.');
end

% Estado inicial en el punto fijo (perturbado 1 %)
Xfp = punto_fijo_edfl(kg(1));
S_pf = Xfp .* (1 + 0.01 * [1 -1 1 -1 1 -1]);

% Las tres cadenas: [ciclo subiendo; ciclo bajando; punto fijo subiendo]
S   = [S_cic(1,:); S_cic(2,:); S_pf];
Amp = nan(Nk, 3);                   % amplitud final (máximo de los tres láseres)
lam = nan(Nk, 3);
Osc = false(Nk, 3);                 % true si la oscilación se sostiene en los tres láseres
t0 = tic;
for s = 1:Nk
    kk = [kg(max(s, i1)); kg(Nk - s + 1); kg(s)];   % la cadena (1) espera en k_ini
    [X, lam_s] = simular_lote(kk, S, Pc);
    for c = 1:3
        a = zeros(1,3);
        o = false(1,3);
        for L = 1:3
            xf = parte_final(X(:, 2*L-1, c), Pc);
            a(L) = max(xf) - min(xf);
            xi = X(1:numel(xf), 2*L-1, c);         % tramo inicial de la ventana
            % se sostiene si la amplitud final es al menos la mitad de la inicial
            o(L) = a(L) > Pc.umbral_A && a(L) >= 0.5 * (max(xi) - min(xi));
        end
        fila = s;
        if c == 2, fila = Nk - s + 1; end
        if c == 1 && s < i1, continue; end        % la cadena (1) aún no arranca
        Amp(fila, c) = max(a);
        lam(fila, c) = lam_s(c);
        Osc(fila, c) = all(o);
    end
    S = squeeze(X(end, :, :))';     % estado final -> condición inicial del siguiente k
    if mod(s, 20) == 0
        fprintf('  %d de %d valores de k (%.1f min)\n', s, Nk, toc(t0)/60);
    end
end
save('barrido_continuacion.mat', 'kg', 'Amp', 'lam');

% Resumen. Ojo: en la cadena (3) la amplitud no llega a cero porque al
% cambiar k el punto fijo se desplaza un poco y cada paso empieza con un
% pequeño transitorio que decae (lambda < 0). Por eso "oscila" se decide
% comparando la amplitud al final de la ventana con la del inicio: si se
% mantiene (al menos la mitad) la oscilación es sostenida; si cae, decae
% hacia el punto fijo.
osc = Osc;
fprintf('\nCadena (1) ciclo, k creciente : oscila en %d de %d valores de k (desde k = %.3f)\n', ...
        nnz(osc(:,1)), Nk - i1 + 1, kg(i1));
fprintf('Cadena (2) ciclo, k decreciente: oscila en %d de %d valores de k', nnz(osc(:,2)), Nk);
if any(~osc(:,2))
    fprintf(' (cae al punto fijo por debajo de k = %.3f)', max(kg(~osc(:,2))) + dk);
end
fprintf('\nCadena (3) punto fijo, k creciente: oscila en %d de %d valores de k\n', nnz(osc(:,3)), Nk);
k_ciclo = kg(osc(:,2));
hueco = any(~osc(i1:end,1)) || any(diff(find(osc(:,2))) > 1);
if hueco
    fprintf('-> El ciclo límite DESAPARECE en algún intervalo de k: posible ventana de supresión.\n');
else
    fprintf(['-> El ciclo límite existe sin interrupción desde k = %.3f hasta 1 y el punto\n' ...
             '   fijo es estable en todo el rango: NO hay ventanas de muerte por amplitud;\n' ...
             '   los dos estados coexisten (biestabilidad).\n'], min(k_ciclo));
end

% Figura
figure('Name', 'Barrido por continuación', 'Position', [100 100 1000 700]);
subplot(2,1,1);
Ap = Amp;  Ap(Ap <= 0) = 1e-16;
semilogy(kg, Ap(:,1), 'b^', kg, Ap(:,2), 'rv', kg, Ap(:,3), 'ko', 'MarkerSize', 4);
hold on; box on
% marcar con relleno los valores de k donde la cadena NO oscila (decae al punto fijo)
for c = 1:3
    marca = {'b^', 'rv', 'ko'};
    nd = ~Osc(:,c) & ~isnan(Amp(:,c));
    semilogy(kg(nd), Ap(nd,c), marca{c}, 'MarkerFaceColor', marca{c}(1), 'MarkerSize', 4);
end
ylabel('amplitud final de x (u.a.)');
legend('(1) ciclo, k creciente', '(2) ciclo, k decreciente', '(3) punto fijo, k creciente', ...
       'Location', 'east');
title('Barrido por continuación (símbolos rellenos: no oscila, decae al punto fijo)');
subplot(2,1,2);
plot(kg, lam(:,1), 'b^', kg, lam(:,2), 'rv', kg, lam(:,3), 'ko', 'MarkerSize', 4);
hold on; box on
plot([kg(1) kg(end)], [0 0], 'k--');
xlabel('k');
ylabel('\lambda_{max} (s^{-1})');
title(['\lambda_{max} de cada cadena. Ojo: con n\_cont = 2^{15} la ventana es corta y la ' ...
       '\lambda de la cadena (3) sale más negativa que Re(\lambda); ver estabilidad\_punto\_fijo']);
guardar_fig(gcf, 'barrido_continuacion', P);
