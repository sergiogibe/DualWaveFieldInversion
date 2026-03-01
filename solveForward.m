function dPred = solveForward(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes)

Nn = length(m);
nf = length(omegas);
nr = length(recNodes);

dPred = zeros(nr, nf);

Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

% Waitbar
wb = waitbar(0, 'Solving forward problem...', ...
    'Name', 'Forward Solve', ...
    'CreateCancelBtn','setappdata(gcbf,''canceling'',1)');
setappdata(wb,'canceling',0);

for k = 1:nf

    % Cancel check
    if getappdata(wb,'canceling')
        delete(wb);
        error('Forward solve canceled.');
    end

    w = omegas(k);

    % System matrix
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    % % Factorize ONCE for this frequency
    % % This is the expensive step, but reused for solves
    % [L,U,P,Q,R] = lu(A);
    % 
    % Source vector
    q = sparse(srcNode,1, W(k), Nn,1);
    % 
    % % Solve using LU factors
    % u = Q * (U \ (L \ (P * (R \ q))));

    u = A \ q;

    % Record receivers
    dPred(:,k) = u(recNodes);

    % Update waitbar
    waitbar(k/nf, wb, sprintf('Frequency %d/%d (%.2f Hz)', ...
        k, nf, omegas(k)/(2*pi)));

end

delete(wb);

end