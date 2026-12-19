function P = parametros()
% Parámetros comunes de todos los programas del artículo
% "Coupling-induced self-pulsing and fractal basin boundaries in a ring of
% three erbium-doped fiber lasers". Es el único archivo que hay que ajustar.
% Revisión 10 - CONFIGURACIÓN EN ANILLO (ver edfl_rhs.m):
%   P1 = 506(1 + k(x3-x1)), P2 = 506(1 + k(x1-x2+x3)), P3 = 506(1 + k(x2-x3)).
% Corre este paquete en una carpeta DISTINTA a la de la configuración
% difusiva (rev. 9): resultados.mat y los demás .mat tienen el mismo nombre
% y se sobrescribirían.

%% Modo rápido
% true: todo corre con tamaños reducidos (para comprobar que el flujo
% funciona en pocos minutos). Los resultados del artículo se obtienen con
% false. Lo leen simular_y_analizar (a través de P.j y P.nstep),
% barrido_continuacion, mapa_cuencas, exponente_incertidumbre y ver_punto_fijo.
P.modo_rapido = false;

%% Barrido de k
P.j = 1:10000;                   % índices
if P.modo_rapido, P.j = 1:100:10000; end
P.k = P.j * 1e-4;                % intensidad de acoplamiento k de cada índice

%% Simulación (mismo integrador que sprfft.m: RK4 de paso fijo)
P.tau    = 1e-7;                 % paso de integración (s)
P.nstep  = 2^18;                 % pasos totales: 2^18 * 1e-7 s = 26.2 ms
if P.modo_rapido, P.nstep = 2^17; end
P.decim  = 2;                    % se guarda 1 de cada P.decim muestras para el análisis
P.dt     = P.tau * P.decim;      % paso de muestreo de las series analizadas (s)
P.lote   = 50;                   % valores de k que se integran a la vez (vectorizado).
                                 % Memoria ~ 6.3 MB por cada valor de k del lote

%% Condiciones iniciales reproducibles
% Se generan UNA vez con la semilla P.semilla y se guardan en P.archivo_CI.
% Mientras ese archivo exista, todas las corridas usan exactamente las
% mismas condiciones iniciales.
P.semilla    = 12345;
P.archivo_CI = 'condiciones_iniciales.mat';
P.modo_CI    = 'aleatorias';     % 'aleatorias': una condición distinta por k (como sprfft.m)
                                 % 'fijas'     : la misma condición inicial para todos los k

%% Láser que se muestra en las gráficas de un solo láser
P.laser = 1;                     % 1, 2 o 3

%% Error de sincronización entre los láseres a y b (gráfica 4)
%  'euclidiana': err = | sqrt( (xa - xb)^2 + (ya - yb)^2 ) |
%                distancia entre los dos láseres en el plano (x, y)
%  'literal'   : err = | sqrt( (xa - xb) + (ya^2 - yb^2) ) |
%                (la fórmula tal como se escribió en el mensaje)
P.tipo_error = 'euclidiana';

%% Diferencia de fase con phi = arctan(y/x) (ver diferencia_fase_xy.m)
P.fase_log = true;               % true: usa ln(x) en lugar de x (órbita más redonda)

%% Exponente de Lyapunov (Benettin, con las ecuaciones variacionales)
P.renorm = 128;                  % renormalización del vector tangente cada P.renorm pasos

%% Análisis
P.frac_transitorio = 0.5;        % fracción inicial de cada serie que se descarta
P.frac_final       = 0.1;        % tramo final para el estado final (A, err, x_est)

% Criterio de oscilación sostenida (ver oscila.m)
P.umbral_A          = 1e-6;
P.decaimiento_max   = 3;
P.decaimiento_claro = 0.3;
P.r2_min            = 0.98;
P.res_fin_max       = 0.1;

% Estado estacionario: amplitud residual final < P.tol_hom * nivel medio
P.tol_hom = 1e-6;

% Comportamiento dinámico de las oscilaciones (ver simular_y_analizar.m)
P.tol_periodico = 1e-3;          % tolerancia relativa para decir que los pulsos se repiten
P.n_max_per     = 8;             % periodo máximo que se busca
P.umbral_caos   = 50;            % lambda (1/s) por encima del cual se considera caos

% Diagramas de bifurcación: últimos máximos locales que se guardan
P.n_picos = 100;

% Colores de EDFL1, EDFL2 y EDFL3
P.col = [0 0.8 0; 0 0 1; 0 0 0];

% Carpeta donde se guardan las figuras (PNG a 300 dpi y .fig)
P.carpeta_figuras = 'figuras';

% Carpeta con series guardadas (solo la usa leer_serie.m si existen archivos)
P.carpeta = '';                  % vacío: las series se simulan. Puedes poner aquí la
                                 % carpeta de las series .dat del anillo (sprfft.m), pero
                                 % solo si se generaron con estas mismas ecuaciones
                                 % (compruébalo con continuar_serie.m)
end
