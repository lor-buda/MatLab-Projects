%% General Decimation-in-Frequency (DIF) IFFT
% Works for any DFT input X of length N = power of 2
%
% USAGE:
%   Simply change the X vector below to any DFT values.
%   N must be a power of 2. Zero-padding is applied automatically if needed.
%
% EXAMPLE INPUT (from notes):
%   X = [54, 3.6569-5.6569j, -6+8j, -7.6569-5.6569j, ...
%        -2, -7.6569+5.6569j, -6-8j, 3.6569+5.6569j];

clc; clear; close all;

%% ---- USER INPUT: Change X here ----
X = [17, 0.5858+3.8284j, 1.0+0.0j, 3.4142+1.8284j, ...
     -3.0, 3.4142-1.8284j, 1.0+0.0j,  0.5858-3.8284j];
%% -----------------------------------

%% Zero-pad to next power of 2 if needed
N_orig = length(X);
N = 2^nextpow2(N_orig);
if N ~= N_orig
    fprintf('Note: Zero-padding from length %d to %d.\n\n', N_orig, N);
    X = [X, zeros(1, N - N_orig)];
end

fprintf('=== DIF IFFT (General, N = %d) ===\n', N);
fprintf('Input X(k):\n');
for k = 0:N-1
    fprintf('  X(%d) = %.4f + %.4fi\n', k, real(X(k+1)), imag(X(k+1)));
end
fprintf('\n');

%% DIF IFFT: same butterfly as DIF FFT but with conjugate twiddles (+j exponent)
%  Input in natural order; output comes out bit-reversed; then scale by 1/N
Y = X;
num_stages = log2(N);

for stage = 1:num_stages
    span       = N / 2^(stage-1);
    half_span  = span / 2;
    num_groups = N / span;

    fprintf('--- Stage %d (span=%d) ---\n', stage, span);

    for group = 0:num_groups-1
        base = group * span;
        for k = 0:half_span-1
            twiddle_exp = k * (N / span);
            W = exp(+1j * 2*pi * twiddle_exp / N);  % conjugate twiddle for IFFT

            idx_top = base + k + 1;
            idx_bot = base + k + half_span + 1;

            top = Y(idx_top);
            bot = Y(idx_bot);

            Y(idx_top) = top + bot;
            Y(idx_bot) = (top - bot) * W;
        end
    end

    fprintf('After stage %d:\n', stage);
    for k = 0:N-1
        fprintf('  [%d] = %.4f + %.4fi\n', k, real(Y(k+1)), imag(Y(k+1)));
    end
    fprintf('\n');
end

%% Correct bit-reversal reorder + 1/N scale
num_bits = log2(N);
br_indices = zeros(1, N);
for i = 0:N-1
    br_indices(i+1) = bin2dec(fliplr(dec2bin(i, num_bits)));
end
x_out = Y(br_indices + 1) / N;

fprintf('=== Final IFFT Output x(k) ===\n');
for k = 0:N-1
    fprintf('  x(%d) = %.4f\n', k, real(x_out(k+1)));
end

%% Verify with MATLAB built-in
x_ref = ifft(X);
err = max(abs(x_out - x_ref));
fprintf('\nMax error vs MATLAB ifft(): %.2e  ', err);
if err < 1e-9
    fprintf('(PASS)\n');
else
    fprintf('(CHECK)\n');
end

%% Plot
figure('Name', sprintf('DIF IFFT  N=%d', N));
subplot(2,1,1);
stem(0:N-1, abs(X), 'filled', 'r'); title('Input |X(k)| — DFT Magnitude');
xlabel('k'); ylabel('|X(k)|'); grid on;

subplot(2,1,2);
stem(0:N-1, real(x_out), 'filled', 'b'); title('DIF IFFT Output x(k)');
xlabel('k'); ylabel('x(k)'); grid on;
