function lambda = solveAdjointFullfieldBC(K, mlump, sxy_node, m, omegas, r_full, bcNodes)
% Solves adjoint for the Dirichlet-elimination system:
%   A_ff^H lambda_f = -conj(r_full(free))
% with lambda(bc)=0.

Nn = length(m);
nf = length(omegas);

lambda = zeros(Nn, nf);

Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

bcNodes = bcNodes(:);
isBC = false(Nn,1);
isBC(bcNodes) = true;
freeNodes = find(~isBC);

for k = 1:nf
    w = omegas(k);
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    Aff = A(freeNodes, freeNodes);

    % full-field residual restricted to free nodes
    rhs_f = -r_full(freeNodes,k);     % sign flip for u2

    lambda_f = (Aff') \ rhs_f;              

    lambda(freeNodes,k) = lambda_f;
    lambda(bcNodes,k) = 0;
end
end