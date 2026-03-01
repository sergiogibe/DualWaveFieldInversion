% function phi = fwiObjective(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes, dObs)
% 
% dPred = solveForward(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
% res = dPred - dObs;
% phi = 0.5 * sum(abs(res(:)).^2);
% 
% end

function phi = fwiObjective(K, mlump, sxy_node, m, omegas, W, srcNodes, recNodes, dObs)

ns = numel(srcNodes);

phi = 0;

for s = 1:ns

    srcNode = srcNodes(s);

    % Forward
    % dPred = solveForward(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
    [~, dPred] = solveForwardFullfield(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
    % dPred(:,:,s) = dPred_s;

    % Residual
    res = dPred - dObs(:,:,s);

    % Misfit accumulate
    phi = phi + 0.5 * sum(abs(res(:)).^2);

end

end