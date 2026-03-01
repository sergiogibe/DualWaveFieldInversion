function lambda = solveAdjoint(K, mlump, sxy_node, m, omegas, residual, recNodes)

Nn = length(m);
nf = length(omegas);

lambda = zeros(Nn, nf);

Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

for k = 1:nf
    w = omegas(k);
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    rhs = sparse(Nn,1);
    rhs(recNodes) = residual(:,k);

    lambda(:,k) = (A') \ rhs;  
end
end
