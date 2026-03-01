function showWavefield(p, t, U, omegas, f_query, mode)
% plot_wavefield_freq:
%   Plots nodal wavefield for the closest frequency to f_query (Hz).
%
% Inputs:
%   p       : Nn x 2 node coordinates
%   t       : Ne x 3 connectivity
%   U       : Nn x nf complex wavefield
%   omegas  : nf x 1 angular frequencies
%   f_query : frequency to plot in Hz
%   mode    : 'abs' | 'real' | 'imag' | 'phase'  (default: 'abs')

if nargin < 6 || isempty(mode), mode = 'abs'; end

freqs = omegas(:)/(2*pi);
[~, k] = min(abs(freqs - f_query));
f_k = freqs(k);

uk = U(:,k);

switch lower(mode)
    case 'abs'
        val = abs(uk);
        ttl = sprintf('|u| at %.3f Hz', f_k);
    case 'real'
        val = real(uk);
        ttl = sprintf('Re(u) at %.3f Hz', f_k);
    case 'imag'
        val = imag(uk);
        ttl = sprintf('Im(u) at %.3f Hz', f_k);
    case 'phase'
        val = angle(uk);
        ttl = sprintf('Phase(u) at %.3f Hz', f_k);
    otherwise
        error('Unknown mode. Use abs, real, imag, or phase.');
end

figure;
patch('Faces', t, 'Vertices', p, ...
      'FaceVertexCData', val, ...
      'FaceColor', 'interp', ...
      'EdgeColor', 'none');
axis equal tight;
xlabel('x'); ylabel('y');
title(ttl);
colorbar;

end