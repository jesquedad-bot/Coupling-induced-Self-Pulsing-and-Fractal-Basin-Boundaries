function robustez_incertidumbre()
% Robustez del exponente de incertidumbre para k = 0.41:
%   (1) convergencia de alfa con el número de condiciones iniciales N,
%   (2) dependencia del intervalo del ajuste log f - log eps,
%   (3) variable perturbada: x1(0) o x2(0),
%   (4) sección: plano (x1(0), x2(0)) con x3(0) = 50, o plano (x1(0), x3(0))
%       con x2(0) = 50.
% En todos los casos y_j(0) = 0.056 y cada condición se integra 2^18 pasos.
% Una condición inicial es incierta si, al desplazar la variable perturbada
% en +eps o -eps, el estado final (ciclo límite si la amplitud pico a pico
% de algún láser en la segunda mitad supera 1; punto fijo si no) cambia.
% Usa edfl_rhs.m (bombeo acotado, bombeo_umax.m).
% Resultado: robustez_incertidumbre_k0.4100.mat y tabla en la consola.

k     = 0.41;
nstep = 2^18;
h     = 1e-7;
eps_v = [1e-1 3e-2 1e-2 3e-3 1e-3 3e-4 1e-4];
lote  = 100;                          % condiciones iniciales por lote
% caso: {nombre, N, variable perturbada (1..6), ejes del plano, semilla}
casos = { 'base: plano (x1,x2), perturba x1', 8000, 1, [1 3], 777;
          'perturba x2',                       4000, 3, [1 3], 777;
          'plano (x1,x3), x2(0)=50',           4000, 1, [1 5], 777 };

R = struct([]);
for ic = 1:size(casos, 1)
    nombre = casos{ic,1}; N = casos{ic,2}; pv = casos{ic,3};
    ejes = casos{ic,4};   rng(casos{ic,5});
    S0 = repmat([50 0.056 50 0.056 50 0.056], N, 1);
    S0(:, ejes) = 104.4 * rand(N, 2);
    c0  = false(N, 1);
    inc = false(N, numel(eps_v));
    fprintf('%s (N = %d)\n', nombre, N);
    for i0 = 1:lote:N
        idx = i0:min(i0+lote-1, N);  n = numel(idx);
        % filas: original, luego +eps y -eps para cada eps
        S = repmat(S0(idx,:), 1 + 2*numel(eps_v), 1);
        for e = 1:numel(eps_v)
            S((2*e-1)*n + (1:n), pv) = S((2*e-1)*n + (1:n), pv) + eps_v(e);
            S((2*e  )*n + (1:n), pv) = S((2*e  )*n + (1:n), pv) - eps_v(e);
        end
        ciclo = clasificar(S, k, nstep, h);
        c0(idx) = ciclo(1:n);
        for e = 1:numel(eps_v)
            cp = ciclo((2*e-1)*n + (1:n));  cm = ciclo((2*e)*n + (1:n));
            inc(idx, e) = (cp ~= c0(idx)) | (cm ~= c0(idx));
        end
        fprintf('  %d / %d\n', idx(end), N);
    end
    R(ic).nombre = nombre; R(ic).N = N; R(ic).c0 = c0; R(ic).inc = inc;
end
save('robustez_incertidumbre_k0.4100.mat', 'R', 'eps_v', 'k');

% ---- tabla ----
for ic = 1:numel(R)
    fprintf('\n%s: %.1f %% al punto fijo\n', R(ic).nombre, 100*mean(~R(ic).c0));
    Ns = R(ic).N;  if ic == 1, Ns = [1000 2000 4000 8000]; end
    for N = Ns
        [a, sa] = ajuste(R(ic).inc(1:N,:), eps_v, 1e-3, 0.1);
        fprintf('  N = %5d: alfa = %.2f +- %.2f, D = %.2f\n', N, a, sa, 2 - a);
    end
    f = mean(R(ic).inc, 1);
    fprintf('  pendientes locales:'); fprintf(' %.2f', diff(log10(f)) ./ diff(log10(eps_v))); fprintf('\n');
end
fprintf('\nIntervalo del ajuste (caso base, N = 8000):\n');
for lim = [1e-3 0.1; 1e-3 0.03; 1e-4 0.1; 3e-3 0.1]'
    [a, sa] = ajuste(R(1).inc, eps_v, lim(1), lim(2));
    fprintf('  %.0e <= eps <= %.0e: alfa = %.2f +- %.2f\n', lim(1), lim(2), a, sa);
end
end

function [a, sa] = ajuste(inc, eps_v, emin, emax)
% Ajuste ponderado de log10 f vs log10 eps, con errores binomiales; solo
% puntos con al menos 5 condiciones inciertas.
N = size(inc, 1);  c = sum(inc, 1);  f = c / N;
ok = c >= 5 & eps_v >= emin & eps_v <= emax;
x = log10(eps_v(ok))';  y = log10(f(ok))';
sy = sqrt(f(ok) .* (1 - f(ok)) / N)' ./ (f(ok)' * log(10));
A = [x, ones(size(x))];  W = diag(1 ./ sy.^2);
Cv = inv(A' * W * A);  p = Cv * A' * W * y;
a = p(1);  sa = sqrt(Cv(1,1));
end

function ciclo = clasificar(S, k, nstep, h)
% Integra con RK4 y devuelve true si algún láser oscila (amplitud > 1).
kk = k * ones(size(S,1), 1);  V = zeros(size(S));
xmax = -inf(size(S,1), 3);  xmin = inf(size(S,1), 3);
for i = 1:nstep
    k1 = edfl_rhs(S, V, kk);
    k2 = edfl_rhs(S + 0.5*h*k1, V, kk);
    k3 = edfl_rhs(S + 0.5*h*k2, V, kk);
    k4 = edfl_rhs(S + h*k3, V, kk);
    S = S + h/6 * (k1 + 2*k2 + 2*k3 + k4);
    if i > nstep/2
        x = S(:, [1 3 5]);
        xmax = max(xmax, x);  xmin = min(xmin, x);
    end
end
ciclo = max(xmax - xmin, [], 2) > 1;
end
