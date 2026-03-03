% main_fwi_helmholtz.m
clear; clc;

%% --- Domain & mesh ---
L  = 500.0;          
nx = 80; ny = 80;  % 2*nx*ny triangles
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
y_src = 0.78 * L;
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
f_all = [2 5 8 11 14 17 20];
f0 = 10;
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
maxIterStage = [4, 4, 5, 5, 6, 6];

% Mask: update only physical region (not PML)
mask_pml = abs(imag(sxy_node)) < 1e-12;
mask = mask_pml;
% Also mask a radius around each source
dx = L / nx;
mask_radius = 12*dx;   
for s = 1:numel(srcNodes)
    src = srcNodes(s);
    dist = hypot(p(:,1) - p(src,1), p(:,2) - p(src,2));
    mask(dist < mask_radius) = false;
end 
Kphys = buildKphys(p, t, mask);

m = m0;
% ===== L-BFGS memory INIT =====
m_mem = 5;                 % memory size (3–7 is good; start with 5)
S = zeros(length(m), m_mem);
Y = zeros(length(m), m_mem);
rho = zeros(m_mem,1);
mem_count = 0;
g_prev = [];
m_prev = [];
% =========================

for stage = 1:length(freqStages)

    alpha = 1e-8;

    mem_count = 0;
    g_prev = [];
    m_prev = [];

    omegas = freqStages{stage};
    idx = ismember(omegas_all, omegas);
    dObs_stage = dObs(:, idx, :);
    W_stage = W_all(idx);
    maxIter = maxIterStage(stage);

    for it = 1:maxIter
        % [phi, g] = dualFieldObjectiveGrad(K, mlump, sxy_node, m, omegas, W_stage, srcNodes, recNodes, dObs_stage);
        [phi, g] = dualFieldObjectiveGradMod(K, Kphys, p, t, mask, mlump, sxy_node, m, omegas, W_stage, srcNodes, recNodes, dObs_stage);

        % zero gradient in PML and sources location
        g(~mask) = 0;
        
        % illumination preconditioner for lower stages
        if stage <= -1
            illum = abs(g);
            illum = smoothGradientGrid(illum, nx, ny, 3);
            pp = 0.5;
            g = g ./ ((illum + 1e-12).^pp);
        end

        % smooth gradient 
        if stage <= 2
            sigma_cells = 0.2 * (cmin / (max(omegas)/(2*pi))) / dx;
            % sigma_cells = max(0.5, min(4.0, sigma_cells));  
            sigma_cells = max(0.5, min(2.0, sigma_cells));  
            if stage >= 3
                sigma_cells = max(0.5, min(1.0, sigma_cells));
            end
            g = smoothGradientGrid(g, nx, ny, sigma_cells);
        end

        % ===== L-BFGS direction =====
        if mem_count == 0
            pdir = g;
        else
            q = g;
            alpha_lbfgs = zeros(mem_count,1);
        
            for i = mem_count:-1:1
                alpha_lbfgs(i) = rho(i) * (S(:,i)' * q);
                q = q - alpha_lbfgs(i) * Y(:,i);
            end
        
            % scaling
            sy = S(:,mem_count)' * Y(:,mem_count);
            yy = Y(:,mem_count)' * Y(:,mem_count);
            gamma = sy / max(yy,1e-12);
        
            r = gamma * q;
        
            for i = 1:mem_count
                beta = rho(i) * (Y(:,i)' * r);
                r = r + S(:,i) * (alpha_lbfgs(i) - beta);
            end
        
            pdir = -r;   

        end

        pdir = pdir / (max(abs(pdir)) + 1e-12);
        % ==========================

        % fixed-step update
        m_new = m + alpha * pdir;

        % objective after step
        phi_new = dualObjectiveMod(p, t, mask, K, mlump, sxy_node, m_new, omegas, W_stage, srcNodes, recNodes, dObs_stage);
        fprintf('Iter %02d | phi=%.6e -> %.6e | dphi=%.3e | ||g||=%.3e | ||dm||/||m||=%.3e\n', ...
            it, phi, phi_new, (phi_new-phi), norm(g), norm(m_new-m)/max(1,norm(m)));

        if phi_new < phi
            m = m_new;
            alpha = min(alpha * 1.5, 1e-6);        
        else
            fprintf('  No improvement. Reduce alpha (alpha = alpha/10)...\n');
            for jj = 1:3
                fprintf('Trying to reduce alpha %02d ... \n', jj)
                alpha = alpha/20;
                m_new_temp = m + alpha * pdir;
                phi_new_temp = dualObjectiveMod(p, t, mask, K, mlump, sxy_node, m_new, omegas, W_stage, srcNodes, recNodes, dObs_stage);
                if phi_new_temp < phi
                    m = m_new;
                    phi_new = phi_new_temp;
                    break;
                end
            end
        end

        % ===== Update L-BFGS memory =====
        if ~isempty(g_prev)
        
            s = m - m_prev;
            y = g - g_prev;
        
            s(~mask) = 0;
            y(~mask) = 0;
        
            sy = s' * y;
        
            if sy > 1e-12 * norm(s) * norm(y)
        
                if mem_count < m_mem
                    mem_count = mem_count + 1;
                    idx_mem = mem_count;
                else
                    S(:,1:end-1) = S(:,2:end);
                    Y(:,1:end-1) = Y(:,2:end);
                    rho(1:end-1) = rho(2:end);
                    idx_mem = m_mem;
                end
        
                S(:,idx_mem) = s;
                Y(:,idx_mem) = y;
                rho(idx_mem) = 1 / sy;
        
            end
        end
        
        g_prev = g;
        m_prev = m;
        % ============================

    end

    model_error = norm(m - m_true) / norm(m_true);
    fprintf('  End of frequency stage.  Model error = %.3e\n', model_error);

    showResults(p, t, m, stage+10);

end
