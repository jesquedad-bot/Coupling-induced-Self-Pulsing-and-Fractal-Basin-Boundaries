function ax = crear_ejes(filas, cols, i, izq_cm)
% Crea los ejes del panel i en una cuadrícula filas x cols con márgenes en
% centímetros (iguales en todas las figuras, sin importar su tamaño), para
% que no se corten ni se encimen las etiquetas de los ejes ni las de panel.
%   izq_cm : (opcional) margen izquierdo en cm; útil si las etiquetas del
%            eje vertical son largas.
if nargin < 4, izq_cm = 1.9; end
h = gcf;
set(h, 'Units', 'centimeters');
p = get(h, 'Position');  W = p(3);  H = p(4);
izq = izq_cm / W;   der = 0.4 / W;   hgap = (izq_cm + 0.4) / W;
abajo = 1.4 / H;    arriba = 0.8 / H; vgap = 2.0 / H;
r = ceil(i / cols);  c = i - (r-1)*cols;
w  = (1 - izq - der - (cols-1)*hgap) / cols;
hh = (1 - abajo - arriba - (filas-1)*vgap) / filas;
x = izq + (c-1)*(w + hgap);
y = 1 - arriba - r*hh - (r-1)*vgap;
ax = axes('Position', [x y w hh]);
end
