function correr_script(nombre)
% Ejecuta el script 'nombre' en su propio espacio de trabajo, para que las
% variables de un programa no interfieran con las del siguiente (lo usa
% ejecutar_todo.m).
t0 = tic;
fprintf('\n################ %s ################\n', nombre);
eval(nombre);
fprintf('---- %s terminó en %.1f min ----\n', nombre, toc(t0)/60);
end
