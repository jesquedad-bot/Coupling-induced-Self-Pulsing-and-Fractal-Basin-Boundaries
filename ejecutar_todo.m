% PROGRAMA MAESTRO: obtiene todos los resultados y figuras del artículo
% "Coupling-induced self-pulsing and fractal basin boundaries in a ring of
% three erbium-doped fiber lasers".
%
% Cada paso corresponde a una afirmación del abstract:
%   1) estabilidad_punto_fijo  : análisis de estabilidad lineal del estado
%                                estacionario; la emisión continua es estable
%                                en todo el rango de k (sin Hopf).
%   2) simular_y_analizar      : integración RK4 para 0 <= k <= 1; diagrama de
%                                bifurcación, lambda_max, comportamiento
%                                (periodo 1), amplitud, frecuencia y
%                                sincronización (llama a graficas y
%                                comportamientos). Genera resultados.mat.
%   3) prueba_muerte_amplitud  : las cuatro pruebas de muerte por amplitud
%                                (usa resultados.mat del paso 2).
%   4) barrido_continuacion    : continuación en k; el ciclo existe desde
%                                k ~ 0.055 y coexiste con el punto fijo.
%   5) mapa_cuencas            : cuencas de atracción en k = 0.41.
%   6) exponente_incertidumbre : alfa y D de la frontera en k = 0.41.
%   7) ver_punto_fijo          : serie que cae al punto fijo en k = 0.41
%                                (relajación amortiguada y su espectro).
%
% Las figuras quedan en la carpeta P.carpeta_figuras ('figuras') y los
% datos en archivos .mat en esta carpeta.
%
% Antes de la corrida completa (varias horas), prueba el flujo con
% P.modo_rapido = true en parametros.m (unos minutos).
% Para saltar un paso, pon false en su lugar en 'correr'.

pasos  = {'estabilidad_punto_fijo', 'simular_y_analizar', 'prueba_muerte_amplitud', ...
          'barrido_continuacion', 'mapa_cuencas', 'exponente_incertidumbre', 'ver_punto_fijo'};
correr = [true, true, true, true, true, true, true];

P = parametros();
if P.modo_rapido
    fprintf('*** MODO RÁPIDO: tamaños reducidos, los resultados NO son los del artículo ***\n');
end
t_total = tic;
for i = 1:numel(pasos)
    if correr(i)
        correr_script(pasos{i});
        drawnow;
    end
end
fprintf('\nTodo terminó en %.1f min. Figuras en la carpeta ''%s''.\n', toc(t_total)/60, P.carpeta_figuras);
