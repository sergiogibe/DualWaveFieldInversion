function lambda = solveAdjointFullfieldModGrad(K, Kphys, mlump, sxy_node, m, omegas, r_full)
% For gradient-mismatch objective:
%   phi = 0.5 * sum_k r^H Kphys r
% Adjoint for u1:
%   A^H lambda = Kphys * r

Nn = length(m);
nf = length(omegas);

lambda = zeros(Nn, nf);
Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

for k = 1:nf
    w = omegas(k);
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    rhs = Kphys * r_full(:,k);        % <-- CHANGED LINE
    lambda(:,k) = (A') \ rhs;
end
end