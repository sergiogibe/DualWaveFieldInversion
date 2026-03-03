function g = computeGradientDual(mlump, sxy_node, omegas, U1, Lam1, U2, Lam2)
% Dual-field gradient wrt m (squared slowness)
% g = sum_k -w^2 * mlump * Re( sxy .* (u1.*conj(l1) + u2.*conj(l2)) )

Nn = length(mlump);
nf = length(omegas);

g = zeros(Nn,1);

for k = 1:nf
    w = omegas(k);

    term1 = U1(:,k) .* conj(Lam1(:,k));
    term2 = U2(:,k) .* conj(Lam2(:,k));

    tmp = sxy_node(:) .* (term1 + term2);

    g = g + (-w^2) * (mlump(:) .* real(tmp));
end
end