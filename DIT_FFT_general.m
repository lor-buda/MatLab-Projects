%% General Decimation-in-Time (DIT) FFT
% Works for any input x of length N = power of 2
%
% USAGE:
%   Simply change the x vector below to any values.
%   N must be a power of 2 (8, 16, 32, 64, ...)
%   If length is not a power of 2, the script zero-pads automatically.
%
% EXAMPLE INPUTS:
%   x = [2 7 1 3 6 2 3 5];       % Example 1 from notes (N=8)
%   x = [1 2 3 4];               % N=4
%   x = [1 0 0 0 0 0 0 0];       % Impulse (N=8)

clc; clear; close all;

%% ---- USER INPUT: Change x here ----
x = [2 7 1 3 6 2 3 5];
%% -----------------------------------

%% Zero-pad to next power of 2 if needed
N_orig = length(x);
N = 2^nextpow2(N_orig);
if N ~= N_orig
    fprintf('Note: Zero-padding input from length %d to %d (next power of 2).\n\n', N_orig, N);
    x = [x, zeros(1, N - N_orig)];
end

fprintf('=== DIT FFT (General, N = %d) ===\n', N);
fprintf('Input x(k) = [%s]\n\n', num2str(x));

%% Correct bit-reversal permutation
% Compute bit-reversed indices manually using log2(N) bits
num_bits = log2(N);
br_indices = zeros(1, N);
for i = 0:N-1
    br_indices(i+1) = bin2dec(fliplr(dec2bin(i, num_bits)));
end
x_br = x(br_indices + 1);  % reorder input

fprintf('Bit-reversal index mapping:\n');
for i = 0:N-1
    fprintf('  x(%d) -> position %d  [value = %.4f]\n', i, br_indices(i+1), x(i+1));
end
fprintf('\nBit-reversed input: [%s]\n\n', num2str(x_br));

%% DIT FFT: iterative Cooley-Tukey butterfly
X = x_br;  % working array starts as bit-reversed input

num_stages = log2(N);

for stage = 1:num_stages
    half_span  = 2^(stage-1);   % half the butterfly span
    span       = 2 * half_span; % full butterfly span
    num_groups = N / span;      % number of butterfly groups at this stage

    fprintf('--- Stage %d ---\n', stage);

    for group = 0:num_groups-1
        base = group * span;  % starting index of this group (0-based)

        for k = 0:half_span-1
            twiddle_exp = k * (N / span);           % exponent for W_N
            W = exp(-1j * 2*pi * twiddle_exp / N);  % twiddle factor W_N^twiddle_exp

            idx_top = base + k + 1;                 % MATLAB 1-indexed
            idx_bot = base + k + half_span + 1;

            top = X(idx_top);
            bot = X(idx_bot) * W;

            X(idx_top) = top + bot;
            X(idx_bot) = top - bot;
        end
    end

    fprintf('After stage %d:\n', stage);
    for k = 0:N-1
        fprintf('  [%d] = %.4f + %.4fi\n', k, real(X(k+1)), imag(X(k+1)));
    end
    fprintf('\n');
end

%% Final result
fprintf('=== Final FFT Output X(k) ===\n');
for k = 0:N-1
    fprintf('  X(%d) = %.4f + %.4fi\n', k, real(X(k+1)), imag(X(k+1)));
end

%% Verify with MATLAB built-in
X_ref = fft(x);
err = max(abs(X - X_ref));
fprintf('\nMax error vs MATLAB fft(): %.2e  ', err);
if err < 1e-9
    fprintf('(PASS)\n');
else
    fprintf('(CHECK — may exceed floating point tolerance)\n');
end

%% Plot
figure('Name', sprintf('DIT FFT  N=%d', N));
subplot(3,1,1);
stem(0:N-1, x, 'filled', 'b'); title('Input x(k)');
xlabel('k'); ylabel('Amplitude'); grid on;

subplot(3,1,2);
stem(0:N-1, abs(X), 'filled', 'r'); title('|X(k)| — Magnitude Spectrum');
xlabel('k'); ylabel('|X(k)|'); grid on;

subplot(3,1,3);
stem(0:N-1, angle(X)*180/pi, 'filled', 'm'); title('Phase Spectrum (degrees)');
xlabel('k'); ylabel('\angle X(k) (°)'); grid on;