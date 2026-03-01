% main_fwi_helmholtz.m
clear; clc;

%% --- Domain & mesh ---
L  = 500.0;          
nx = 150; ny = 150;  % 2*nx*ny triangles
[p, t] = meshGen(L, nx, ny);
Nn = size(p,1); Ne = size(t,1);
% showMesh(p, t);

%% --- PML parameters (square outer layer) ---
pml.thickness = 0.15*L;    % physical thickness
pml.m         = 3;         % polynomial order
pml.sigmaMax  = 60;        % strength (tune)
pml.omegaRef  = 2*pi*10;   % reference omega used to scale sigma (optional)

%% --- Frequencies for FWI (start low!) ---
% freqs =  5:1:20;            % Hz (example)
% omegas = 2*pi*freqs;
freqStages = {
    [2 5]*2*pi
    [2 5 8]*2*pi
    [2 5 8 11]*2*pi
    [2 5 8 11 14]*2*pi
    [2 5 8 11 14 17]*2*pi
    [2 5 8 11 14 17 20]*2*pi
    [2 5 8 11 14 17 20 23]*2*pi
};

%% --- True model (for synthetic data) ---
c_true = 1500*ones(Nn,1);

% Inclusion A:
xc = 0.55*L; yc = 0.55*L; r = 0.05*L;
mask = (p(:,1)-xc).^2 + (p(:,2)-yc).^2 < r^2;
c_true(mask) = 3000;

% Inclusion B:
xc = 0.25*L; yc = 0.3*L; r = 0.08*L;
mask = (p(:,1)-xc).^2 + (p(:,2)-yc).^2 < r^2;
c_true(mask) = 3000;

m_true = 1./(c_true.^2);

%% --- Initial model ---
c0 = 1500*ones(Nn,1);

% Initial guess anomaly:
% xc = 0.4*L; yc = 0.4*L; r = 0.07*L;
% mask = (p(:,1)-xc).^2 + (p(:,2)-yc).^2 < r^2;
xc = 0.55*L; yc = 0.55*L; r = 0.04*L;
mask = (p(:,1)-xc).^2 + (p(:,2)-yc).^2 < r^2;
c0(mask) = 1500;
m0 = 1./(c0.^2);

%% --- Check max frequency allowed ---
cmin = min(c_true);
fmax = checkMaxFrequencyAllowed(p, t, cmin);
if max(cellfun(@max, freqStages)) < fmax
    disp('WARNING: Reduce max frequency of analysis, refine your mesh or reduce the domain size!');
    return;
end

%% --- Source and receiver nodes ---
y_src = 0.7 * L;
x_src = linspace(0.2*L, 0.8*L, 4);
srcNodes = arrayfun(@(x) findNode(p, x, y_src), x_src);

nrec = 20;
rx = linspace(0.2*L, 0.8*L, nrec)';
% top line
ry_top = 0.8*L * ones(nrec,1);
recNodes_top = arrayfun(@(i) findNode(p, rx(i), ry_top(i)), 1:nrec)';
% bottom line
ry_bot = 0.2*L * ones(nrec,1);
recNodes_bot = arrayfun(@(i) findNode(p, rx(i), ry_bot(i)), 1:nrec)';
% right line
r_right = 0.8*L * ones(nrec,1);
recNodes_right = arrayfun(@(i) findNode(p, r_right(i), rx(i)), 1:nrec)';

% combine lines
% recNodes = [recNodes_top; recNodes_bot; recNodes_right];
recNodes = [recNodes_top];

%% --- Preassemble frequency-independent parts ---
% PML stretch factors at nodes & elements
[pmlNode, pmlElem] = pmlProfile(p, t, L, pml);

% Assemble stiffness with PML (depends on sx,sy but not omega, not m)
K = assembleKPML(p, t, pmlElem);

% Lumped mass weights (geometry-only)
mlump = assembleMgeo(p, t);

% Node-wise sxy = sx*sy (used in mass term)
sxy_node = pmlNode.sx .* pmlNode.sy;

showMeshPML(p, t, pmlElem, srcNodes, recNodes, m_true);

%% --- Synthetic observed data from true model ---
f_all = [2 5 8 11 14 17 20 23];
f0 = 12;
omegas_all = 2*pi*f_all;
W_all = rickerSpectrum(omegas_all, f0);
% showRickerPulse(f0, 1e-4);

ns = numel(srcNodes);
nr = numel(recNodes);
nf = numel(omegas_all);
dObs = zeros(nr, nf, ns);

wb = waitbar(0,'Generating observed data...');
for s = 1:ns
    srcNode = srcNodes(s);
    waitbar(s/ns, wb, sprintf('Shot %d of %d', s, ns));
    [~, dObs(:,:,s)] = solveForwardFullfield( ...
        K, mlump, sxy_node, m_true, omegas_all, W_all, srcNode, recNodes);
end
delete(wb);

%% --- Debug inversion: projected steepest descent (fixed step) ---
maxIterStage = [25, 10, 8, 6, 4, 4, 3];

% Mask: update only physical region (not PML)
mask_pml = abs(imag(sxy_node)) < 1e-12;
mask = mask_pml;
% Also mask a radius around each source
dx = L / nx;
mask_radius = 4*dx;   
for s = 1:numel(srcNodes)
    src = srcNodes(s);
    dist = hypot(p(:,1) - p(src,1), p(:,2) - p(src,2));
    mask(dist < mask_radius) = false;
end

% Fixed step size (start small!)
alpha = 1e-8;   % <-- try 1e-10, then 1e-9, 1e-8 if stable

m = m0;

for stage = 1:length(freqStages)

    omegas = freqStages{stage};
    idx = ismember(omegas_all, omegas);
    dObs_stage = dObs(:, idx, :);
    W_stage = W_all(idx);
    maxIter = maxIterStage(stage);

    for it = 1:maxIter
        [phi, g] = fwiObjectiveGrad(K, mlump, sxy_node, m, omegas, W_stage, srcNodes, recNodes, dObs_stage);

        % zero gradient in PML
        g(~mask) = 0;
        
        % illumination preconditioner for lower stages
        if stage <= -1
            illum = abs(g);
            illum = smoothGradientGrid(illum, nx, ny, 3);
            pp = 0.5;
            g = g ./ ((illum + 1e-12).^pp);
        end

        % smooth gradient 
        sigma_cells = 0.2 * (cmin / (max(omegas)/(2*pi))) / dx;
        % sigma_cells = max(0.5, min(4.0, sigma_cells));  
        sigma_cells = max(0.5, min(2.0, sigma_cells));  
        if stage >= 3
            sigma_cells = max(0.5, min(1.0, sigma_cells));
        end
        g = smoothGradientGrid(g, nx, ny, sigma_cells);

        % optional: normalize just for scaling (helps choose alpha)
        if stage <= 20
            g = g / (max(abs(g)) + 1e-12);
        end

        % steepest descent direction
        pdir = g;

        % fixed-step update
        m_new = m + alpha * pdir;

        % objective after step
        phi_new = fwiObjective(K, mlump, sxy_node, m_new, omegas, W_stage, srcNodes, recNodes, dObs_stage);

        fprintf('Iter %02d | phi=%.6e -> %.6e | dphi=%.3e | ||g||=%.3e | ||dm||/||m||=%.3e\n', ...
            it, phi, phi_new, (phi_new-phi), norm(g), norm(m_new-m)/max(1,norm(m)));

        if phi_new >= phi
            fprintf('  No improvement. Reduce alpha (alpha = alpha/10).\n');
            alpha = alpha/10;
            % break;
        end

        m = m_new;
    end

    model_error = norm(m - m_true) / norm(m_true);
    fprintf('  End of frequency stage.  Model error = %.3e\n', model_error);

    showResults(p, t, m, stage+10);

end

