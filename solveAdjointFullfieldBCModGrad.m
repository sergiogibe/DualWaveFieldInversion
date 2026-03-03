function lambda = solveAdjointFullfieldBCModGrad(K, Kphys, mlump, sxy_node, m, omegas, r_full, bcNodes)
% Adjoint for Dirichlet-elimination wavefield u2:
%   A_ff^H lambda_f = - (Kphys * r)_f
% with lambda(bc)=0.

Nn = length(m);
nf = length(omegas);

lambda = zeros(Nn, nf);
Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

bcNodes = bcNodes(:);
isBC = false(Nn,1);
isBC(bcNodes) = true;
freeNodes = find(~isBC);

% Recommended: do not penalize mismatch on the Dirichlet-enforced nodes
r_full(bcNodes,:) = 0;

for k = 1:nf
    w = omegas(k);
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    Aff = A(freeNodes, freeNodes);

    rhs_all = Kphys * r_full(:,k);     % <-- CHANGED LINE
    rhs_f   = -rhs_all(freeNodes);     % sign flip for u2

    lambda_f = (Aff') \ rhs_f;

    lambda(freeNodes,k) = lambda_f;
    lambda(bcNodes,k)   = 0;
end
end