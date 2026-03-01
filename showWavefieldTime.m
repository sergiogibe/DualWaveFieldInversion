function showWavefieldTime(p, t, U, omegas, tmax, dt, mode, fps)
% animate_wavefield_time:
%   Builds an approximate time-domain field from frequency-domain solutions
%   and animates it over the mesh.
%
% Inputs:
%   p      : Nn x 2 node coordinates
%   t      : Ne x 3 connectivity
%   U      : Nn x nf complex field (each column corresponds to omegas(k))
%   omegas : nf x 1 angular frequencies (rad/s)
%   tmax   : max time to animate (seconds)
%   dt     : time step for frames (seconds)
%   mode   : 'real' (default) | 'abs'
%   fps    : frames per second for pacing (default 30)
%
% Notes:
%   - This is a Fourier synthesis, not a true time-domain solve.
%   - If nf is small, you may see periodic artifacts. Still useful for QC.

if nargin < 7 || isempty(mode), mode = 'real'; end
if nargin < 8 || isempty(fps),  fps  = 30;     end

omegas = omegas(:);
nf = length(omegas);

% Precompute for speed
U = double(U);
Uconj = conj(U);

times = 0:dt:tmax;
nt = numel(times);

% Set up plot
figure;
h = patch('Faces', t, 'Vertices', p, ...
          'FaceVertexCData', zeros(size(p,1),1), ...
          'FaceColor', 'interp', 'EdgeColor', 'none');
axis equal tight;
xlabel('x'); ylabel('y');
colorbar;

% Fix color scale based on an estimate from a few sample times
sampleIdx = unique(round(linspace(1, nt, min(nt, 10))));
vals = [];
for ii = sampleIdx
    tt = times(ii);
    ph = exp(-1i * omegas * tt);         % nf x 1
    ut = real(U * ph);                   % Nn x 1
    if strcmpi(mode,'abs'), ut = abs(ut); end
    vals = [vals; ut(:)]; %#ok<AGROW>
end
vmax = max(abs(vals));
if vmax < 1e-14, vmax = 1; end
if strcmpi(mode,'abs')
    caxis([0, vmax]);
else
    caxis([-vmax, vmax]);
end

title(sprintf('Time synthesis (%s), t = %.4f s', mode, 0));

% Animation loop
pauseTime = 1 / fps;

for it = 1:nt
    tt = times(it);

    % Fourier synthesis: u(t) = Re( sum_k U(:,k) e^{-i w_k t} )
    % ph = exp(-1i * omegas * tt);     % nf x 1
    t0 = 4 / max(omegas/(2*pi));  % good default shift
    ph = exp(-1i * omegas * (tt - t0));
    ut = real(U * ph);              % Nn x 1

    if strcmpi(mode,'abs')
        ut = abs(ut);
    end

    set(h, 'FaceVertexCData', ut);
    title(sprintf('Time synthesis (%s), t = %.4f s', mode, tt));

    drawnow;
    pause(pauseTime);
end
end