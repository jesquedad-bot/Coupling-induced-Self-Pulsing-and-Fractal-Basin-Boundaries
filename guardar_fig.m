function guardar_fig(h, nombre, P)
% Guarda la figura h en P.carpeta_figuras como PNG (300 dpi) y, en MATLAB,
% también como .fig para poder editarla después.
if nargin < 3, P = parametros(); end
if ~exist(P.carpeta_figuras, 'dir')
    mkdir(P.carpeta_figuras);
end
base = fullfile(P.carpeta_figuras, nombre);
print(h, [base '.png'], '-dpng', '-r300');
if ~exist('OCTAVE_VERSION', 'builtin')
    savefig(h, [base '.fig']);
end
fprintf('  figura guardada: %s.png\n', base);
end
