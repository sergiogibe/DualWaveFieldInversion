function phi = dualObjective(K, mlump, sxy_node, m, omegas, W, srcNodes, recNodes, dObs)

ns = numel(srcNodes);

phi = 0;

for s = 1:ns

    srcNode = srcNodes(s);

    % Forward 1 and 2
    [U1, ~] = solveForwardFullfield(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
    [U2, ~] = solveForwardFullfieldBC(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes, recNodes, dObs(:,:,s));

    % Residual
    res_full = U1 - U2;
    res_full(recNodes,:) = 0;

    % Misfit
    phi = phi + 0.5 * sum(abs(res_full(:)).^2);

end

end