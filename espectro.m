function [f, S] = espectro(x, dt)
% Espectro de potencia unilateral (en dB) de la serie, con ventana de Hann.

n = numel(x);
w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));       % ventana de Hann
X = fft((x - mean(x)) .* w);
S = 10*log10(abs(X(1:floor(n/2))).^2 + eps);
f = (0:floor(n/2)-1)' / (n*dt);
end
