function [pmlNode, pmlElem] = pmlProfile(p, t, L, pml)
% Complex stretch factors s_x, s_y for square PML around domain edges.
% Inside non-PML: s=1. In PML: s = 1 + i*sigma/omegaRef (or omega).

Nn = size(p,1);
Ne = size(t,1);

% Node-based sigma profiles
sigx = zeros(Nn,1);
sigy = zeros(Nn,1);

x = p(:,1); y = p(:,2);
d = pml.thickness;
m = pml.m;

% Distance into PML from left/right
dxL = max(0, d - x);
dxR = max(0, x - (L - d));
dx  = max(dxL, dxR);

dyB = max(0, d - y);
dyT = max(0, y - (L - d));
dy  = max(dyB, dyT);

% Polynomial grading in PML: sigma ~ (dist/d)^m
sigx = pml.sigmaMax * (dx./d).^m;
sigy = pml.sigmaMax * (dy./d).^m;

% Complex stretch: s = 1 + i*sigma/omegaRef
omegaRef = max(pml.omegaRef, 1e-6);
sx = 1 + 1i*(sigx/omegaRef);
sy = 1 + 1i*(sigy/omegaRef);

pmlNode.sx = sx;
pmlNode.sy = sy;

% Element centroid values (for stiffness)
sx_e = zeros(Ne,1);
sy_e = zeros(Ne,1);
for e = 1:Ne
    nodes = t(e,:);
    xc = mean(p(nodes,1));
    yc = mean(p(nodes,2));

    dxL = max(0, d - xc);
    dxR = max(0, xc - (L - d));
    dx  = max(dxL, dxR);

    dyB = max(0, d - yc);
    dyT = max(0, yc - (L - d));
    dy  = max(dyB, dyT);

    sigx_c = pml.sigmaMax * (dx/d)^m;
    sigy_c = pml.sigmaMax * (dy/d)^m;

    sx_e(e) = 1 + 1i*(sigx_c/omegaRef);
    sy_e(e) = 1 + 1i*(sigy_c/omegaRef);
end

pmlElem.sx = sx_e;
pmlElem.sy = sy_e;
end