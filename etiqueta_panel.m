function etiqueta_panel(ax, letra)
% Escribe la etiqueta de panel, por ejemplo '(a)', arriba a la izquierda de
% los ejes ax, a 1.6 cm a la izquierda del borde del eje (dentro del margen
% que deja crear_ejes.m).
h = get(ax, 'Parent');
set(h, 'Units', 'centimeters');  pf = get(h, 'Position');
pa = get(ax, 'Position');                   % normalizada
ancho_cm = pa(3) * pf(3);
text(ax, -1.6 / ancho_cm, 1.02, letra, 'Units', 'normalized', 'FontWeight', 'bold', ...
     'FontSize', 12, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
end
