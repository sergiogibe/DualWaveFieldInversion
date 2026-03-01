function W = rickerSpectrum(omegas, f0)
a = (pi*f0)^2;
W = (omegas.^2) .* exp(-(omegas.^2)./(4*a));
W = W(:);
end