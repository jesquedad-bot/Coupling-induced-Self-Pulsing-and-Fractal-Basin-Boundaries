function [Xfp, re_fp, f_fp, f_modos] = punto_fijo_edfl(kvec)
% Rama de puntos fijos (estado estacionario) del sistema de tres EDFL y su
% estabilidad, para cada valor de k.
% CONFIGURACIÓN EN ANILLO (rev. 10): P2 tiene el término +k*x3, que no se
% anula cuando los tres láseres son iguales. Por eso, para k > 0:
%   - el punto fijo es INHOMOGÉNEO (el láser 2 recibe más bombeo y queda en
%     otro nivel; los láseres 1 y 3 también se separan) y
%   - su posición SÍ depende de k.
% En k = 0 los láseres están desacoplados y el punto fijo es el homogéneo
% x* = 1.1038; la rama se sigue desde ahí por continuación.
%   Xfp   : Nk x 6, punto fijo [x1 y1 x2 y2 x3 y3]
%   re_fp : Nk x 1, Re del eigenvalor dominante del Jacobiano (1/s).
%           < 0: el punto fijo es estable; > 0: inestable.
%   f_fp  : Nk x 1, frecuencia de la oscilación amortiguada alrededor del
%           punto fijo, |Im(lambda)| / (2 pi) (Hz), del eigenvalor dominante.
%           Si varios pares empatan en Re(lambda) se toma el de menor
%           frecuencia.
%   f_modos: Nk x 3, frecuencias de los TRES pares de eigenvalores (Hz),
%           ordenadas de menor a mayor.
% A diferencia de la configuración difusiva, aquí los tres pares NO tienen
% por qué compartir Re(lambda): el punto fijo cambia con k y con él los
% términos de la diagonal (a*y - b, -d*x - 1 + P*g*e).
% Se resuelve f(S) = 0 por Newton con continuación en k: se recorre una
% malla de k desde 0 (paso <= dk_max) hasta el mayor k pedido, y cada
% solución es el punto de partida de la siguiente. Así funciona aunque se
% pida un solo k grande (por ejemplo punto_fijo_edfl(0.5)).

dk_max = 0.005;

kq = kvec(:);
km = max([kq; 0]);
nm = max(1, ceil(km / dk_max));
kr = unique([linspace(0, km, nm + 1)'; kq]);     % malla de continuación (ordenada)
Nr = numel(kr);

Xs    = nan(Nr, 6);
re_s  = nan(Nr, 1);
f_s   = nan(Nr, 1);
fm_s  = nan(Nr, 3);
S     = [1.1038 0.01 1.1038 0.01 1.1038 0.01];   % estimación inicial (k = 0)
I6    = eye(6);
aviso = false;

for i = 1:Nr
    kk = kr(i);
    conv = false;
    for it = 1:60
        f = edfl_rhs(S, zeros(1,6), kk);
        J = jacobiano(S, kk, I6);
        dS = -(J \ f')';
        S = S + dS;
        if norm(dS ./ max(abs(S), 1e-3)) < 1e-12
            conv = true;
            break
        end
    end
    if ~conv && ~aviso
        warning('punto_fijo_edfl: Newton no convergió en k = %.4f', kk);
        aviso = true;
    end
    J  = jacobiano(S, kk, I6);
    ev = eig(J);
    re_max = max(real(ev));
    empate = abs(real(ev) - re_max) <= 1e-6 * abs(re_max);   % empates numéricos
    Xs(i,:) = S;
    re_s(i) = re_max;
    f_s(i)  = min(abs(imag(ev(empate)))) / (2*pi);
    fa = sort(abs(imag(ev))) / (2*pi);                      % [f1 f1 f2 f2 f3 f3]
    fm_s(i,:) = fa(2:2:end)';
end

% Resultados en los k pedidos, en el orden en que se pidieron
[~, ir] = ismember(kq, kr);
Xfp     = Xs(ir, :);
re_fp   = re_s(ir);
f_fp    = f_s(ir);
f_modos = fm_s(ir, :);
end

function J = jacobiano(S, kk, I6)
% Jacobiano 6x6 a partir de los productos J*e_i de edfl_rhs.
[~, Jt] = edfl_rhs(repmat(S, 6, 1), I6, kk * ones(6,1));
J = Jt';
end
