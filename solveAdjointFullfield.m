function lambda = solveAdjointFullfield(K, mlump, sxy_node, m, omegas, r_full)
% Solves: A^H Lambda = conj(r_full)  (full-field RHS)
% r_full: Nn x nf complex, r_full(:,k) = u1(:,k) - u2(:,k)

Nn = length(m);
nf = length(omegas);

lambda = zeros(Nn, nf);
Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

for k = 1:nf
    w = omegas(k);
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    rhs = r_full(:,k);     
    lambda(:,k) = (A') \ rhs;    
end
end