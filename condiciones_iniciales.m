function CI = condiciones_iniciales(P)
% Tabla de condiciones iniciales (10000 x 6) [x1 y1 x2 y2 x3 y3], una fila
% por índice j. Se genera una sola vez y se guarda en P.archivo_CI; las
% corridas siguientes la leen del archivo. Así los resultados son
% reproducibles aunque haya multiestabilidad, sin guardar series temporales.
%
% Los intervalos son los mismos de sprfft.m:
%   x ~ U(0, 4.5 + 0.1*999)        = U(0, 104.4)
%   y ~ U(0, 0.102 + 0.00001*999)  = U(0, 0.11199)

if exist(P.archivo_CI, 'file')
    S = load(P.archivo_CI);
    CI = S.CI;
    if size(CI, 1) >= max(P.j)
        return
    end
end

jmax = max(10000, max(P.j));
if exist('rng', 'builtin') || exist('rng', 'file')
    rng(P.semilla, 'twister');
else
    rand('twister', P.semilla);                  %#ok<RAND>  (Octave antiguo)
end
U = rand(jmax, 6);
escala = [104.4 0.11199 104.4 0.11199 104.4 0.11199];
CI = U .* escala;

if strcmp(P.modo_CI, 'fijas')
    CI = repmat(CI(1,:), jmax, 1);
end

save(P.archivo_CI, 'CI');
fprintf('Condiciones iniciales generadas (semilla %d) y guardadas en %s\n', ...
        P.semilla, P.archivo_CI);
end
