function phi = objectiveGradMismatch(p, t, U1, U2, mask)
% objectiveGradMismatch_noPML
%   phi = 0.5 * sum_k ∫_{Omega_phys} ||∇u1 - ∇u2||^2 dΩ
%   where Omega_phys excludes any element touching the PML.
%
% Inputs:
%   p        : Nn x 2 node coordinates
%   t        : Ne x 3 triangle connectivity
%   sxy_node : Nn x 1 complex PML factor (imag part nonzero in PML)
%   U1       : Nn x nf complex wavefield
%   U2       : Nn x nf complex wavefield
%   tol      : small threshold, e.g. 1e-12
%
% Output:
%   phi      : scalar real objective

Ne = size(t,1);
nf = size(U1,2);

isPhys = mask;

phi = 0;

for e = 1:Ne
    nodes = t(e,:);

    % Exclude any triangle that touches PML
    if ~(isPhys(nodes(1)) && isPhys(nodes(2)) && isPhys(nodes(3)))
        continue;
    end

    x = p(nodes,1);
    y = p(nodes,2);

    % Twice area (signed)
    twoA = (x(2)-x(1))*(y(3)-y(1)) - (x(3)-x(1))*(y(2)-y(1));
    A = 0.5 * abs(twoA);
    if A == 0
        continue;
    end

    % P1 basis gradients (constant per triangle)
    b1 = y(2) - y(3);  c1 = x(3) - x(2);
    b2 = y(3) - y(1);  c2 = x(1) - x(3);
    b3 = y(1) - y(2);  c3 = x(2) - x(1);

    denom = twoA;  % signed 2A is fine
    gradN1 = [b1; c1] / denom;
    gradN2 = [b2; c2] / denom;
    gradN3 = [b3; c3] / denom;

    for k = 1:nf
        u1 = U1(nodes,k);
        u2 = U2(nodes,k);

        gradu1 = u1(1)*gradN1 + u1(2)*gradN2 + u1(3)*gradN3;
        gradu2 = u2(1)*gradN1 + u2(2)*gradN2 + u2(3)*gradN3;

        dg = gradu1 - gradu2;  % 2x1 complex

        phi = phi + 0.5 * A * (abs(dg(1))^2 + abs(dg(2))^2);
    end
end

phi = real(phi);
end