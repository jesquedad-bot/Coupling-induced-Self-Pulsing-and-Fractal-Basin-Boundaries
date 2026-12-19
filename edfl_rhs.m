function [f, Jv] = edfl_rhs(S, V, kk)
% Ecuaciones de los tres EDFL acoplados, escritas para muchos valores de k
% a la vez. CONFIGURACIÓN EN ANILLO (revisión 10):
%   P1 = 506 (1 + k(x3 - x1))           EDFL1 recibe de 3
%   P2 = 506 (1 + k(x1 - x2 + x3))      EDFL2 recibe de 1 y de 3
%   P3 = 506 (1 + k(x2 - x3))           EDFL3 recibe de 2
% Ojo: el término +k*x3 de P2 NO es difusivo (no se anula cuando x1 = x2 = x3),
% así que con k > 0 el punto fijo es inhomogéneo y se desplaza con k
% (ver punto_fijo_edfl.m).
% (La configuración difusiva de la revisión 9 era
%   P1 = 506(1 + k(x2-x1) + k(x3-x1)), P2 = 506(1 + k(x1-x2)),
%   P3 = 506(1 + k(x1-x3) + k(x2-x3)).)
%   S  : nb x 6, estados [x1 y1 x2 y2 x3 y3] (una fila por valor de k)
%   V  : nb x 6, vectores tangentes (para el exponente de Lyapunov)
%   kk : nb x 1, transmitancia óptica k de cada fila
%   f  : nb x 6, derivadas dS/dt
%   Jv : nb x 6, producto Jacobiano * V (ecuaciones variacionales)

a = 6.6207e7;  b = 7.4151e6;  c = 0.0163;  d = 4.0763e3;  c0 = 0.3075;

x1 = S(:,1); y1 = S(:,2);
x2 = S(:,3); y2 = S(:,4);
x3 = S(:,5); y3 = S(:,6);

% Bombeo modulado (acoplamiento), configuración en anillo
P1 = 506 * (1 + (x3 - x1)      .* kk);
P2 = 506 * (1 + (x1 - x2 + x3) .* kk);
P3 = 506 * (1 + (x2 - x3)      .* kk);

Y1 = y1 + c0;  e1 = exp(-18 * (1 - Y1/0.6150));  G1 = 1 - e1;
Y2 = y2 + c0;  e2 = exp(-18 * (1 - Y2/0.6150));  G2 = 1 - e2;
Y3 = y3 + c0;  e3 = exp(-18 * (1 - Y3/0.6150));  G3 = 1 - e3;

f = [a*x1.*y1 - b*x1 + c*Y1, -d*x1.*y1 - Y1 + P1.*G1, ...
     a*x2.*y2 - b*x2 + c*Y2, -d*x2.*y2 - Y2 + P2.*G2, ...
     a*x3.*y3 - b*x3 + c*Y3, -d*x3.*y3 - Y3 + P3.*G3];

if nargout < 2
    return
end

% Jacobiano aplicado a V
g  = -18/0.6150;                                 % dG/dy = g * e
u1 = V(:,1); w1 = V(:,2);
u2 = V(:,3); w2 = V(:,4);
u3 = V(:,5); w3 = V(:,6);
q  = 506 * kk;

% Derivadas del bombeo respecto a [x1 x2 x3]:
%   dP1/dx = q*[-1 0 1],  dP2/dx = q*[1 -1 1],  dP3/dx = q*[0 1 -1]
Jv = [(a*y1 - b).*u1 + (a*x1 + c).*w1, ...
      -d*y1.*u1 + (-d*x1 - 1 + P1.*g.*e1).*w1 + q.*G1.*(u3 - u1), ...
      (a*y2 - b).*u2 + (a*x2 + c).*w2, ...
      -d*y2.*u2 + (-d*x2 - 1 + P2.*g.*e2).*w2 + q.*G2.*(u1 - u2 + u3), ...
      (a*y3 - b).*u3 + (a*x3 + c).*w3, ...
      -d*y3.*u3 + (-d*x3 - 1 + P3.*g.*e3).*w3 + q.*G3.*(u2 - u3)];
end
