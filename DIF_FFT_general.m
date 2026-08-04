%% General Decimation-in-Frequency (DIF) FFT
% Works for any input x of length N = power of 2
%
% USAGE:
%   Simply change the x vector below to any values.
%   N must be a power of 2. Zero-padding is applied automatically if needed.
%
% EXAMPLE INPUTS:
%   x = [2 5 7 6 4 3 9 5];   % Example 3 from notes (N=8)
%   x = [1 2 3 4 5 6 7 8];   % N=8
%   x = [1 1 1 1];           % N=4

clc; clear; close all;

%% ---- USER INPUT: Change x here ----
x = [2 5 7 6 4 3 9 5];
%% -----------------------------------

%% Zero-pad to next power of 2 if needed
N_orig = length(x);
N = 2^nextpow2(N_orig);
if N ~= N_orig
    fprintf('Note: Zero-padding input from length %d to %d.\n\n', N_orig, N);
    x = [x, zeros(1, N - N_orig)];
end

fprintf('=== DIF FFT (General, N = %d) ===\n', N);
fprintf('Input x(k) = [%s]\n\n', num2str(x));

%% DIF FFT: input in natural order; output comes out in bit-reversed order
X = x;
num_stages = log2(N);

for stage = 1:num_stages
    span       = N / 2^(stage-1);   % span shrinks each stage
    half_span  = span / 2;
    num_groups = N / span;

    fprintf('--- Stage %d (span=%d) ---\n', stage, span);

    for group = 0:num_groups-1
        base = group * span;
        for k = 0:half_span-1
            twiddle_exp = k * (N / span);
            W = exp(-1j * 2*pi * twiddle_exp / N);

            idx_top = base + k + 1;
            idx_bot = base + k + half_span + 1;

            top = X(idx_top);
            bot = X(idx_bot);

            X(idx_top) = top + bot;
            X(idx_bot) = (top - bot) * W;
        end
    end

    fprintf('After stage %d:\n', stage);
    for k = 0:N-1
        fprintf('  [%d] = %.4f + %.4fi\n', k, real(X(k+1)), imag(X(k+1)));
    end
    fprintf('\n');
end

%% Correct bit-reversal to get natural-order X(k)
num_bits = log2(N);
br_indices = zeros(1, N);
for i = 0:N-1
    br_indices(i+1) = bin2dec(fliplr(dec2bin(i, num_bits)));
end
X_out = X(br_indices + 1);

fprintf('=== Final FFT Output X(k) (after bit-reversal reorder) ===\n');
for k = 0:N-1
    fprintf('  X(%d) = %.4f + %.4fi\n', k, real(X_out(k+1)), imag(X_out(k+1)));
end

%% Verify with MATLAB built-in
X_ref = fft(x);
err = max(abs(X_out - X_ref));
fprintf('\nMax error vs MATLAB fft(): %.2e  ', err);
if err < 1e-9
    fprintf('(PASS)\n');
else
    fprintf('(CHECK)\n');
end

%% Plot
figure('Name', sprintf('DIF FFT  N=%d', N));
subplot(3,1,1);
stem(0:N-1, x, 'filled', 'b'); title('Input x(k)');
xlabel('k'); ylabel('Amplitude'); grid on;

subplot(3,1,2);
stem(0:N-1, abs(X_out), 'filled', 'r'); title('|X(k)| — Magnitude Spectrum');
xlabel('k'); ylabel('|X(k)|'); grid on;

subplot(3,1,3);
stem(0:N-1, angle(X_out)*180/pi, 'filled', 'm'); title('Phase Spectrum (degrees)');
xlabel('k'); ylabel('\angle X(k) (°)'); grid on;
