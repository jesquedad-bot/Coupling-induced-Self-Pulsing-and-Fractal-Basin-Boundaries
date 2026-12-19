function X = integrar_estado(S, N, h, kk)
% RK4 de paso fijo, solo el estado (sin ecuaciones variacionales): rápido.
% Se usa para ver series temporales concretas (ver_punto_fijo.m).
X = zeros(N, 6);
for i = 1:N
    k1 = edfl_rhs(S,          zeros(1,6), kk);
    k2 = edfl_rhs(S + h/2*k1, zeros(1,6), kk);
    k3 = edfl_rhs(S + h/2*k2, zeros(1,6), kk);
    k4 = edfl_rhs(S + h*k3,   zeros(1,6), kk);
    S = S + h/6*(k1 + 2*k2 + 2*k3 + k4);
    X(i,:) = S;
end
end
