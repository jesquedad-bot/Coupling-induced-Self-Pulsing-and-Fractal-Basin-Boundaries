function n = periodo_pulsos(x, P)
% Periodo de una oscilación pulsada a partir de las alturas de sus pulsos
% (segunda mitad de la serie). Si las alturas se repiten cada n pulsos
% (n = 1, ..., P.n_max_per) con tolerancia P.tol_periodico relativa a la
% amplitud, devuelve n. Si no se repiten, devuelve NaN (cuasiperiódico o
% caótico).

n = NaN;
v = pulsos(x);
v = v(ceil(numel(v)/2):end);
A = max(x) - min(x);
if A <= 0 || numel(v) < 3 * P.n_max_per
    return
end
for m = 1:P.n_max_per
    if max(abs(v(1+m:end) - v(1:end-m))) <= P.tol_periodico * A
        n = m;
        return
    end
end
end
