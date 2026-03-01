function showRickerPulse(f0, dt, nPeriods)
% plot_ricker_time_freq  Visualize Ricker pulse in time and frequency
%
% Inputs:
%   f0       : peak frequency (Hz)
%   dt       : time step (s)
%   nPeriods : number of periods to show (default = 6)
%
% Example:
%   plot_ricker_time_freq(8, 1e-4, 6)

if nargin < 3, nPeriods = 6; end

% Choose time window based on frequency
T = nPeriods / f0;
t = (-T/2 : dt : T/2).';

% Ricker definition
a = (pi*f0)^2;
w = (1 - 2*a*t.^2) .* exp(-a*t.^2);

% Normalize
w = w / max(abs(w));

% FFT
N = length(w);
W = fftshift(fft(w));
fs = 1/dt;
f = (-N/2 : N/2-1).' * fs/N;

Amp = abs(W);
Amp = Amp / max(Amp);

figure;

subplot(2,1,1)
plot(t, w, 'LineWidth', 1.5)
grid on
xlabel('Time (s)')
ylabel('Amplitude')
title(sprintf('Ricker wavelet (f_0 = %.2f Hz)', f0))

subplot(2,1,2)
plot(f, Amp, 'LineWidth', 1.5)
grid on
xlabel('Frequency (Hz)')
ylabel('|W(f)|')
title('Frequency spectrum')

xlim([0, 3*f0])

end