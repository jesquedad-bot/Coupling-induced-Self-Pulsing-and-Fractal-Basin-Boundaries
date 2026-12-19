% PROGRAMA PRINCIPAL (revisión 10, CONFIGURACIÓN EN ANILLO: P1 = 506(1+k(x3-x1)),
% P2 = 506(1+k(x1-x2+x3)), P3 = 506(1+k(x2-x3)); ver edfl_rhs.m).
% Simula el sistema de tres EDFL acoplados
% y lo analiza en un solo paso, sin guardar series temporales.
%
% Para cada valor de k:
%   1) Se integra con RK4 (paso P.tau, P.nstep pasos) desde las condiciones
%      iniciales guardadas en condiciones_iniciales.mat (reproducible).
%   2) Junto con el sistema se integran las ecuaciones variacionales para
%      el máximo exponente de Lyapunov (Benettin).
%   3) Sobre la parte estacionaria (segunda mitad) se calculan:
%      - máximos locales de x de cada láser (diagrama de bifurcación)
%      - si cada láser oscila o llegó al punto fijo
%      - frecuencia principal del espectro de Fourier
%      - error de sincronización (ver P.tipo_error)
%      - diferencia de fase con phi = arctan(y/x) (ver diferencia_fase_xy.m)
%      - comportamiento dinámico: punto fijo, periodo n, cuasiperiódico o caos
%   4) Se guarda todo en resultados.mat, se hacen las gráficas (graficas.m)
%      y las figuras de cada comportamiento (comportamientos.m).

P  = parametros();
CI = condiciones_iniciales(P);
Nk = numel(P.j);
k  = P.k;
pares = [1 2; 2 3; 3 1];

A      = nan(Nk, 3);     % amplitud final de x
x_est  = nan(Nk, 3);     % valor final de x
y_est  = nan(Nk, 3);     % valor final de y
AD     = false(Nk, 3);   % true si el láser no oscila
err    = nan(Nk, 3);     % error de sincronización de cada pareja
dfase  = nan(Nk, 3);     % diferencia de fase de cada pareja, phi = arctan(y/x)
PLV    = nan(Nk, 3);
f_pri  = nan(Nk, 3);     % frecuencia principal (Hz)
lambda = nan(Nk, 1);     % máximo exponente de Lyapunov (1/s)
n_per  = nan(Nk, 1);     % periodo de la oscilación (número de pulsos distintos)
picos  = nan(Nk, P.n_picos, 3);

lotes = 1:P.lote:Nk;
t_ini = tic;
for b = 1:numel(lotes)
    ids = lotes(b) : min(lotes(b) + P.lote - 1, Nk);
    [X, lambda(ids)] = simular_lote(P.k(ids)', CI(P.j(ids), :), P);

    for m = 1:numel(ids)
        n  = ids(m);
        xe = cell(1,3);  ye = cell(1,3);
        xf = cell(1,3);  yf = cell(1,3);
        for L = 1:3
            xe{L} = X(:, 2*L-1, m);              % intensidad (parte estacionaria)
            ye{L} = X(:, 2*L,   m);              % inversión de población
            xf{L} = parte_final(xe{L}, P);
            yf{L} = parte_final(ye{L}, P);
            A(n,L)     = max(xf{L}) - min(xf{L});
            x_est(n,L) = mean(xf{L});
            y_est(n,L) = mean(yf{L});
            AD(n,L)    = ~oscila(xe{L}, P);

            if ~AD(n,L)
                % Diagrama de bifurcación: últimos máximos locales de x
                vmax = maximos_locales(xe{L});
                vmax = vmax(max(1, end - P.n_picos + 1):end);
                picos(n, 1:numel(vmax), L) = vmax;

                % Fourier: frecuencia del pico más alto del espectro
                [f, S] = espectro(xe{L}, P.dt);
                [Sp, ip] = maximos_locales(S);
                if ~isempty(Sp)
                    [~, i] = max(Sp);
                    f_pri(n,L) = (ip(i) - 1) * (f(2) - f(1));
                end
            else
                picos(n, 1, L) = x_est(n,L);     % punto fijo: su valor estacionario
            end
        end

        for p = 1:3
            a = pares(p,1);
            c = pares(p,2);
            err(n,p) = error_sincronizacion(xf{a}, yf{a}, xf{c}, yf{c}, P);
            if ~AD(n,a) && ~AD(n,c)
                [dfase(n,p), PLV(n,p)] = diferencia_fase_xy(xe{a}, ye{a}, xe{c}, ye{c}, P);
            end
        end

        % Periodo de la oscilación del láser P.laser (alturas de sus pulsos)
        if ~AD(n, P.laser)
            n_per(n) = periodo_pulsos(xe{P.laser}, P);
        end
    end

    t = toc(t_ini);
    fprintf('Lote %d de %d (k hasta %.4f) | %.1f min transcurridos, faltan ~%.1f min\n', ...
            b, numel(lotes), P.k(ids(end)), t/60, t/60 * (numel(lotes) - b) / b);
end
clear X

% Comportamiento dinámico de cada k:
%   0 punto fijo (los tres láseres dejan de oscilar)
%   n = 1..P.n_max_per  oscilación periódica de periodo n
%   P.n_max_per + 1     cuasiperiódico (oscila, no se repite, lambda ~ 0)
%   P.n_max_per + 2     caótico (oscila, no se repite, lambda > P.umbral_caos)
%   -1                  supresión parcial (unos láseres oscilan y otros no)
din = -ones(Nk, 1);
din(all(AD, 2)) = 0;
osc = ~any(AD, 2);
din(osc & ~isnan(n_per)) = n_per(osc & ~isnan(n_per));
din(osc & isnan(n_per) & lambda <= P.umbral_caos) = P.n_max_per + 1;
din(osc & isnan(n_per) & lambda >  P.umbral_caos) = P.n_max_per + 2;

save('resultados.mat', 'P', 'k', 'pares', 'A', 'x_est', 'y_est', 'AD', 'err', ...
     'dfase', 'PLV', 'f_pri', 'lambda', 'n_per', 'picos', 'din');
fprintf('\nResultados guardados en resultados.mat (%.1f min en total)\n', toc(t_ini)/60);

graficas
comportamientos
