function [U, dPred] = solveForwardFullfield(K, mlump, sxy_node, m, omegas, W, srcNode, recNodes)
% solve_forward_fullfield:
%   Solves Helmholtz for each frequency and returns full nodal fields.
%
% Outputs:
%   U     : Nn x nf complex wavefield (each column is one frequency)
%   dPred : Nr x nf receiver samples (optional, empty if recNodes not given)

Nn = length(m);
nf = length(omegas);

if nargin < 8 || isempty(recNodes)
    recNodes = [];
end

nr = length(recNodes);
if nr > 0
    dPred = zeros(nr, nf);
else
    dPred = [];
end

U = zeros(Nn, nf);

Mdiag_base = mlump(:) .* m(:) .* sxy_node(:);

% Waitbar (optional; remove if you don't want it)
% wb = waitbar(0, 'Solving forward full-field...', ...
%     'Name', 'Forward Full-Field', ...
%     'CreateCancelBtn','setappdata(gcbf,''canceling'',1)');
% setappdata(wb,'canceling',0);

for k = 1:nf
    % if getappdata(wb,'canceling')
    %     delete(wb);
    %     error('Forward full-field solve canceled.');
    % end

    w = omegas(k);
    A = K - (w^2) * spdiags(Mdiag_base, 0, Nn, Nn);

    % Factorize once per frequency
    % [L,Uu,P,Q,R] = lu(A);

    q = sparse(srcNode,1, W(k), Nn,1);

    % uk = Q * (Uu \ (L \ (P * (R \ q))));

    % U(:,k) = uk;

    U(:,k) = A \ q; 

    if nr > 0
        dPred(:,k) = U(recNodes, k);
    end

    % waitbar(k/nf, wb, sprintf('Frequency %d/%d (%.2f Hz)', k, nf, omegas(k)/(2*pi)));
end

% delete(wb);
end