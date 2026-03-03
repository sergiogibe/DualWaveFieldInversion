function [phi, g] = dualFieldObjectiveGrad(K, mlump, sxy_node, m, omegas, W, srcNodes, recNodes, dObs)
% Given U1 and U2 (both Nn x nf), compute:
%   r_full, phi, adjoints, and gradient.

ns = numel(srcNodes);
Nn = length(m);

phi  = 0;
g    = zeros(Nn,1);
dPred = zeros(length(recNodes), length(omegas), ns);

% --- Waitbar ---
wb = waitbar(0, 'Starting...', ...
    'Name', 'FWI Multi-shot', ...
    'CreateCancelBtn','setappdata(gcbf,''canceling'',1)');
setappdata(wb,'canceling',0);

for s = 1:ns

    % Cancel check
    if getappdata(wb,'canceling')
        delete(wb);
        error('FWI canceled by user.');
    end

    % Update waitbar text
    waitbar(s/ns, wb, sprintf('Solving shot %d of %d...', s, ns));

    srcNode = srcNodes(s);

    % Forward 1 and 2
    [U1, ~] = solveForwardFullfield(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
    [U2, ~] = solveForwardFullfieldBC(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes, recNodes, dObs(:,:,s));

    % Residual
    res_full = U1 - U2;

    % Exclude Dirichlet nodes from the misfit (recommended)
    res_full(recNodes,:) = 0;

    % Misfit
    phi = phi + 0.5 * sum(abs(res_full(:)).^2);

    % Adjoint 1 and 2
    Lambda1 = solveAdjointFullfield(K, mlump, sxy_node, m, omegas, res_full);
    Lambda2 = solveAdjointFullfieldBC(K, mlump, sxy_node, m, omegas, res_full, recNodes);

    % Gradient (accumulate)
    g = g + computeGradientDual(mlump, sxy_node, omegas, U1, Lambda1, U2, Lambda2);

end

delete(wb);

end