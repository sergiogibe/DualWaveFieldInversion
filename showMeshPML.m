function showMeshPML(p, t, pmlElem, srcNodes, recNodes, m_true, mode)
% showMeshPML: plot triangular mesh, highlight PML elements, optionally show
% sources/receivers, and (optionally) overlay material model (m or c).
%
% Inputs:
%   p        : Nn x 2 node coordinates
%   t        : Ne x 3 connectivity (triangles)
%   pmlElem  : struct with fields .sx, .sy (Ne x 1 complex stretch factors)
%   srcNodes : (optional) Ns x 1 vector of source node indices
%   recNodes : (optional) Nr x 1 vector of receiver node indices
%   m_true   : (optional) Nn x 1 slowness^2 model (m = 1/c^2) to visualize
%   mode     : (optional) 'm' (default) or 'c' to visualize velocity
%
% Example:
%   showMeshPML(p,t,pmlElem,srcNode,recNodes,m_true,'c')

if nargin < 4, srcNodes = []; end
if nargin < 5, recNodes = []; end
if nargin < 6, m_true  = []; end
if nargin < 7 || isempty(mode), mode = 'c'; end

% Element is PML if it has any damping in x or y
isPML = (imag(pmlElem.sx(:)) > 1e-14) | (imag(pmlElem.sy(:)) > 1e-14);

figure; hold on;

% --- NEW (minimal): plot material field if provided ---
hField = [];
if ~isempty(m_true)
    switch lower(mode)
        case 'm'
            field = m_true(:);
            fieldLabel = 'm = 1/c^2';
        case 'c'
            field = 1 ./ sqrt(max(m_true(:), 1e-20));
            fieldLabel = 'c';
        otherwise
            error('mode must be ''m'' or ''c''.');
    end

    hField = patch('Faces', t, 'Vertices', p, ...
        'FaceVertexCData', field, ...
        'FaceColor', 'interp', ...
        'EdgeColor', 'none');

    cb = colorbar; %#ok<NASGU>

    % --- NEW: custom white → gray colormap ---
    ncol = 256;
    cmap = [linspace(1,0.4,ncol)' linspace(1,0.4,ncol)' linspace(1,0.4,ncol)'];
    colormap(cmap);

    % Optional: improve contrast by fixing limits
    caxis([min(field) max(field)]);

    cb.Label.String = fieldLabel;
    % title(sprintf('Model (%s) with PML + sources/receivers', fieldLabel));
end

% Plot physical mesh edges (non-PML triangles)
if any(~isPML)
    trisurf(t(~isPML,:), p(:,1), p(:,2), zeros(size(p,1),1), ...
        'EdgeColor', [0.4 0.4 0.5], 'FaceColor', 'none');
end

% Plot PML triangles (filled)
if any(isPML)
    patch('Faces', t(isPML,:), 'Vertices', p, ...
          'FaceColor', [1 0.7 0.2], 'FaceAlpha', 0.35, ...
          'EdgeColor', [0.9 0.4 0.0], 'LineWidth', 0.8);
end

% Plot sources
hS = [];
if ~isempty(srcNodes)
    srcNodes = srcNodes(:);
    hS = plot(p(srcNodes,1), p(srcNodes,2), 'p', ...
        'MarkerSize', 12, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k');
end

% Plot receivers
hR = [];
if ~isempty(recNodes)
    recNodes = recNodes(:);
    hR = plot(p(recNodes,1), p(recNodes,2), 'o', ...
        'MarkerSize', 6, 'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'k');
end

axis equal tight;
xlabel('x'); ylabel('y');

% If no model provided, keep original title
if isempty(m_true)
    title('Mesh with PML highlighted (+ sources/receivers)');
end

% Legend handling
legendEntries = {};
legendHandles = [];

% --- NEW (minimal): add model to legend if present ---
if ~isempty(hField)
    legendEntries{end+1} = 'Model field';
    legendHandles(end+1) = hField; %#ok<AGROW>
end

legendEntries{end+1} = 'Physical mesh edges';
legendHandles(end+1) = plot(nan,nan,'-','Color',[0.65 0.65 0.65]); %#ok<AGROW>

legendEntries{end+1} = 'PML region';
legendHandles(end+1) = patch(nan,nan,[1 0.7 0.2], 'FaceAlpha',0.35, 'EdgeColor',[0.9 0.4 0.0]); %#ok<AGROW>

if ~isempty(hS)
    legendEntries{end+1} = 'Sources';
    legendHandles(end+1) = hS; %#ok<AGROW>
end
if ~isempty(hR)
    legendEntries{end+1} = 'Receivers';
    legendHandles(end+1) = hR; %#ok<AGROW>
end

legend(legendHandles, legendEntries, 'Location','best');

hold off;
delete(cb);
end