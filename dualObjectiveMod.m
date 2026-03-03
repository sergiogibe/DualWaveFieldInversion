function phi = dualObjectiveMod(p, t, mask, K, mlump, sxy_node, m, omegas, W, srcNodes, recNodes, dObs)

ns = numel(srcNodes);
phi = 0;

for s = 1:ns

    srcNode = srcNodes(s);

    % Forward 1 and 2
    [U1, ~] = solveForwardFullfield(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
    [U2, ~] = solveForwardFullfieldBC(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes, recNodes, dObs(:,:,s));

    % (Optional) keep this to be consistent with your "Dirichlet nodes excluded" logic
    % NOTE: This does NOT change objectiveGradMismatch() directly, since it integrates gradients,
    % but keeping it is fine and matches your dual-field setup.
    U1(recNodes,:) = U2(recNodes,:);   % equivalent to zeroing (U1-U2) at Dirichlet nodes

    % Misfit (CHANGED): gradient-based mismatch over physical elements
    phi = phi + objectiveGradMismatch(p, t, U1, U2, mask);

end

phi = real(phi);
end