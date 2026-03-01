% function [phi, g, dPred] = fwiObjectiveGrad(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes, dObs)
% 
% % Forward
% [U, dPred] = solveForwardFullfield(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
% 
% % Residual
% res = dPred - dObs;
% 
% % Misfit
% phi = 0.5 * sum(abs(res(:)).^2);
% 
% % Adjoint
% Lambda = solveAdjoint(K, mlump, sxy_node, m, omegas, res, recNodes);
% 
% % Gradient
% g = computeGradient(mlump, sxy_node, omegas, U, Lambda);
% 
% end


function [phi, g, dPred] = fwiObjectiveGrad(K, mlump, sxy_node, m, omegas, W, srcNodes, recNodes, dObs)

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

    % Forward
    [U, dPred_s] = solveForwardFullfield(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes);
    % dPred(:,:,s) = dPred_s;

    % Residual
    res = dPred_s - dObs(:,:,s);

    % Misfit
    phi = phi + 0.5 * sum(abs(res(:)).^2);

    % Adjoint
    Lambda = solveAdjoint(K, mlump, sxy_node, m, omegas, res, recNodes);

    % Gradient (accumulate)
    g = g + computeGradient(mlump, sxy_node, omegas, U, Lambda);
end

delete(wb);

end
