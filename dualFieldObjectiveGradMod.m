function [phi, g] = dualFieldObjectiveGradMod( ...
    K, Kphys, p, t, mask, mlump, sxy_node, m, omegas, W, srcNodes, recNodes, dObs)

ns = numel(srcNodes);
Nn = length(m);

phi  = 0;
g    = zeros(Nn,1);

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
    [U1, ~] = solveForwardFullfield( ...
        K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);

    [U2, ~] = solveForwardFullfieldBC( ...
        K, mlump, sxy_node, m, omegas, W, srcNode, recNodes, recNodes, dObs(:,:,s));

    % Residual (still needed for adjoints)
    res_full = U1 - U2;

    % Exclude Dirichlet nodes from the residual (you enforce u2 there)
    res_full(recNodes,:) = 0;

    % --- MISFIT (CHANGED): gradient-based objective on physical elements ---
    phi = phi + objectiveGradMismatch(p, t, U1, U2, mask);

    % --- ADJOINTS (CHANGED): use Kphys inside the adjoint routines ---
    Lambda1 = solveAdjointFullfieldModGrad(K, Kphys, mlump, sxy_node, m, omegas, res_full);
    Lambda2 = solveAdjointFullfieldBCModGrad(K, Kphys, mlump, sxy_node, m, omegas, res_full, recNodes);

    % Gradient (same formula)
    g = g + computeGradientDual(mlump, sxy_node, omegas, U1, Lambda1, U2, Lambda2);

end

delete(wb);
end