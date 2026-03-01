function [U, dPred] = solveForwardFullfieldBC(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes, bcNodes, uBC)
% Solves (K - w^2*diag(mlump.*m.*sxy)) u = q
% with Dirichlet constraints u(bcNodes) = uBC(:,k) for each frequency k
% using elimination (method 1).

Nn = length(m);
nf = length(omegas);
nr = numel(recNodes);

U     = zeros(Nn, nf);
dPred = zeros(nr, nf);

Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

bcNodes = bcNodes(:);
isBC = false(Nn,1); 
isBC(bcNodes) = true;
freeNodes = find(~isBC);

for k = 1:nf
    w = omegas(k);
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    % same source as before
    q = sparse(srcNode, 1, W(k), Nn, 1);

    ub = uBC(:,k);

    Aff = A(freeNodes, freeNodes);
    Afb = A(freeNodes, bcNodes);

    rhs_f = q(freeNodes) - Afb * ub;
    uf = Aff \ rhs_f;

    uk = zeros(Nn,1);
    uk(bcNodes) = ub;
    uk(freeNodes) = uf;

    U(:,k) = uk;
    dPred(:,k) = uk(recNodes);
end
end