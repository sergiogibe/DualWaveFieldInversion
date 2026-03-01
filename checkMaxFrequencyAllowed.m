function fmax = checkMaxFrequencyAllowed(p, t, cmin, Nppw)
% max_frequency_allowed  Compute maximum safe frequency for FEM mesh
%
% Inputs:
%   p     : Nn x 2 node coordinates
%   t     : Ne x 3 triangle connectivity
%   cmin  : minimum wave speed in domain
%   Nppw  : points per wavelength (default 10)
%
% Output:
%   fmax  : maximum recommended frequency (Hz)

if nargin < 4
    Nppw = 10;
end

Ne = size(t,1);

% Compute all triangle edge lengths
hmin = inf;

for e = 1:Ne
    
    nodes = t(e,:);
    
    x1 = p(nodes(1),:);
    x2 = p(nodes(2),:);
    x3 = p(nodes(3),:);
    
    % edge lengths
    l1 = norm(x1-x2);
    l2 = norm(x2-x3);
    l3 = norm(x3-x1);
    
    hmin = min([hmin, l1, l2, l3]);
    
end

% Compute maximum frequency
fmax = cmin / (Nppw * hmin);

fprintf('Minimum element size hmin = %.6f\n', hmin);
fprintf('Maximum recommended frequency fmax = %.2f Hz\n', fmax);

end