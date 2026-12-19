% Muestra una serie temporal que cae al PUNTO FIJO para un k dado (un k donde
% el punto fijo coexiste con el ciclo límite; revísalo en el diagrama de
% bifurcación de simular_y_analizar) y explica por qué el
% punto fijo tiene una frecuencia en el espectro de Fourier.
%
% El punto fijo del sistema es un FOCO: sus eigenvalores dominantes son
% complejos (sigma +- i*omega, con sigma < 0). Por eso la trayectoria llega
% al punto fijo ESPIRALEANDO, con oscilaciones de relajación amortiguadas a
% la frecuencia f_relax = omega/2pi = Im(lambda)/2pi. Esa es la frecuencia
% que aparece en la gráfica de Fourier: no es una oscilación sostenida, es
% el modo amortiguado con el que el láser se apaga.
%
% Uso: ajusta k_ver y ejecuta  ver_punto_fijo
% (busca automáticamente una condición inicial que caiga al punto fijo).

k_ver   = 0.41;                                  % <-- valor de k (el del artículo)
max_ci  = 300;                                   % CI a probar hasta hallar el punto fijo

P  = parametros();
CI = condiciones_iniciales(P);

% Buscar una CI que caiga al punto fijo: se simulan lotes de P.lote CI a la
% vez (vectorizado) y se toma la primera que no oscila en los tres láseres
fprintf('Buscando una condición inicial que caiga al punto fijo en k = %.4f...\n', k_ver);
j_pf = 0;
for b = 1:P.lote:max_ci
    ids = b:min(b + P.lote - 1, max_ci);
    Xb  = simular_lote(k_ver * ones(numel(ids), 1), CI(ids, :), P);
    for q = 1:numel(ids)
        if ~oscila(Xb(:,1,q), P) && ~oscila(Xb(:,3,q), P) && ~oscila(Xb(:,5,q), P)
            j_pf = ids(q);  break;
        end
    end
    if j_pf > 0, break; end
end
clear Xb
if j_pf == 0
    error('No encontré punto fijo en %d CI; prueba otro k o sube max_ci.', max_ci);
end
fprintf('La condición inicial #%d cae al punto fijo.\n', j_pf);

% Serie completa de esa CI con resolución total (paso P.tau)
P.decim = 1;  P.dt = P.tau;
X = integrar_estado(CI(j_pf,:), P.nstep, P.tau, k_ver);

t = (0:P.nstep-1)' * P.tau;
x = X(:,1);

% Eigenvalores del punto fijo (frecuencia teórica de relajación)
[~, re, f] = punto_fijo_edfl(k_ver);
tau_ms = -1/re * 1e3;
fprintf('Punto fijo: Re(lambda) = %.0f 1/s  (tau = %.2f ms)\n', re, tau_ms);
fprintf('Frecuencia de relajación Im(lambda)/2pi = %.2f kHz\n', f/1e3);

% Espectros por tramos
ntr = round(3e-3 / P.tau);                       % transitorio: primeros 3 ms
[ftr, Str] = espectro(x(1:ntr), P.tau);
xst = parte_estacionaria(x, P);                  % ventana estacionaria (2.ª mitad)
[fst, Sst] = espectro(xst, P.tau);
fprintf('Amplitud pico a pico: inicio %.3g  ->  ventana estacionaria %.3g\n', ...
        max(x(1:ntr))-min(x(1:ntr)), max(xst)-min(xst));

% Figura
figure('Name', sprintf('Punto fijo k = %.4f', k_ver), 'Position', [100 100 1150 700]);

subplot(2,2,1);
plot(t*1e3, x, 'k'); box on
xlabel('t (ms)'); ylabel('x_1 (u.a.)');
title('(a) Serie del punto fijo: la oscilación se amortigua y se apaga');

subplot(2,2,2);
m = t <= 2e-3;
plot(t(m)*1e3, x(m), 'k'); box on
xlabel('t (ms)'); ylabel('x_1');
title(sprintf('(b) Zoom 0-2 ms: relajación amortiguada (\\tau = %.2f ms)', tau_ms));

subplot(2,2,3);
plot(ftr/1e3, Str, 'b'); hold on; box on
plot([f f]/1e3, ylim, 'r--');
xlim([0 100]);
xlabel('frecuencia (kHz)'); ylabel('potencia (dB)');
title('(c) Fourier del transitorio: pico en la frecuencia de relajación');
legend('transitorio (0-3 ms)', sprintf('Im(\\lambda)/2\\pi = %.1f kHz', f/1e3));

subplot(2,2,4);
plot(fst/1e3, Sst, 'g'); box on
xlim([0 100]);
xlabel('frecuencia (kHz)'); ylabel('potencia (dB)');
title('(d) Fourier de la ventana estacionaria: amplitud ~0, misma frecuencia');
guardar_fig(gcf, sprintf('ver_punto_fijo_k%.4f', k_ver), P);
