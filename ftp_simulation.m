%% Fourier Transform Profilometry - 2D FFT based Synthetic Example
% --------------------------------------------------------------------------
% Script Name:    ftp_simulation.m
% Description:    Demonstrates FTP using 2D Fourier transform to extract
%                 first-order spectrum and reconstruct 3D surface.
% --------------------------------------------------------------------------

clc;
clear;
close all;

%% 1. Parameters Setup
% Image size
N = 512;
[x, y] = meshgrid(1:N, 1:N);

% Fringe parameters
f0 = 1/16;              % Fundamental frequency (cycles/pixel)
k = 2*pi*f0;            % Angular frequency
reference_fringes = cos(k*x);   % Vertical reference fringes

% Filter parameters (Gaussian bandwidth)
filter_sigma = 0.025;    % Standard deviation in normalized frequency
filter_radius = 0.045;   % Filter radius for ideal bandpass filter (circle)
use_gaussian = 0;    % true: Gaussian filter, false: ideal bandpass

% Phase-to-height relation parameters (typical values)
w = 2*pi*f0;            % Spatial frequency
L = 2;                  % [m] Distance camera/projector to surface
D = 0.5;                % [m] Distance camera to projector
K = w*D/L;              % Phase-height coefficient

%% 2. Generate Test Objects (Two examples)

% Example A: Gaussian bell (smooth surface)
sigma = 100;
center = [N/2, N/2];
object_gauss = 2 * exp(-((x-center(1)).^2 + (y-center(2)).^2) / (2*sigma^2));
% figure,surf(x,y,object_gauss,'EdgeColor', 'none'); colorbar;

% Example B: Pyramid (sharp features)
object_pyramid = 2 * (1 - abs(x - N/2)/(N/2)) .* (1 - abs(y - N/2)/(N/2));
object_pyramid = max(0, object_pyramid);
% figure,surf(x,y,object_pyramid,'EdgeColor', 'none'); colorbar;

% Select which object to process (change to 2 for pyramid)
object_choice = 1;  % 1: Gaussian, 2: Pyramid

if object_choice == 1
    object_phase = object_gauss;
    object_name = 'Gaussian';
else
    object_phase = object_pyramid;
    object_name = 'Pyramid';
end

% Create deformed fringes by modulating the phase
deformed_fringes = cos(k*x + object_phase);

%% 3. FTP Reconstruction using 2D FFT

% Compute 2D FFT of reference and deformed fringes
F_ref = fftshift(fft2(reference_fringes));
F_def = fftshift(fft2(deformed_fringes));

% Create frequency coordinates
[u, v] = meshgrid(-N/2:N/2-1, -N/2:N/2-1);
u_norm = u / N;  % Normalized frequency
v_norm = v / N;

% Locate the first-order spectrum (carrier frequency)
% For vertical fringes, carrier is at (f0, 0) in normalized frequency
% Create bandpass filter around the first-order peak
if use_gaussian
    % Gaussian bandpass filter
    filter = exp(-((u_norm - f0).^2 + v_norm.^2) / (2*filter_sigma^2));
else
    % Ideal bandpass filter (circle)
    filter = zeros(N, N);
    dist = sqrt((u_norm - f0).^2 + v_norm.^2);
    filter(dist < filter_radius) = 1;
end
% figure,surf(filter,'EdgeColor','none'),colorbar;

% Apply filter to both spectra
F_ref_filtered = F_ref .* filter;
F_def_filtered = F_def .* filter;

% Inverse FFT to get complex signals
complex_ref = ifft2(ifftshift(F_ref_filtered));
complex_def = ifft2(ifftshift(F_def_filtered));

% Extract and unwrap phase
phase_ref = angle(complex_ref);
phase_def = angle(complex_def);

% Simple 2D phase unwrapping (using MATLAB's built-in function)
% Note: For complex objects, a more robust unwrapper may be needed
phase_ref_unwrapped = unwrap(phase_ref, [], 2);  % Unwrap along rows
phase_ref_unwrapped = unwrap(phase_ref_unwrapped, [], 1);  % Then along columns

phase_def_unwrapped = unwrap(phase_def, [], 2);
phase_def_unwrapped = unwrap(phase_def_unwrapped, [], 1);

% Compute phase difference
phase_diff = phase_def_unwrapped - phase_ref_unwrapped;

% Remove any NaN values
phase_diff(isnan(phase_diff)) = 0;

%% 4. Phase-to-Height Conversion
height = phase_diff / K;

% Handle potential division by zero or invalid values
height(isinf(height) | isnan(height)) = 0;

% Calculate error metrics
phase_error = phase_diff - object_phase;
rmse_phase = sqrt(mean(phase_error(:).^2));
max_error_phase = max(abs(phase_error(:)));

%% 5. Results Visualization

% Figure 1: Fringe patterns
figure('Position', [50, 50, 1200, 400]);

% Reference fringes
subplot(1, 3, 1);
imagesc(reference_fringes);
colormap(gca, 'gray');
title('Reference Fringes');
xlabel('X (pixels)'); ylabel('Y (pixels)');
axis equal tight;
colorbar;

% Deformed fringes
subplot(1, 3, 2);
imagesc(deformed_fringes);
colormap(gca, 'gray');
title(['Deformed Fringes - ', object_name]);
xlabel('X (pixels)'); ylabel('Y (pixels)');
axis equal tight;
colorbar;

% True object (imposed phase)
subplot(1, 3, 3);
surf(x, y, object_phase, 'EdgeColor', 'none');
title('True Object Shape');
xlabel('X'); ylabel('Y'); zlabel('Phase (rad)');
view(45, 30);
colorbar;

% Figure 2: Frequency Domain Visualization
figure('Position', [50, 100, 1200, 400]);

% Magnitude spectrum of reference fringes
subplot(1, 3, 1);
imagesc(u_norm(1,:), v_norm(:,1), log(abs(F_ref) + 1));
title('FFT Magnitude - Reference');
xlabel('u (cycles/pixel)'); ylabel('v (cycles/pixel)');
axis equal tight;
colorbar;
hold on;
plot(f0, 0, 'r*', 'MarkerSize', 10, 'LineWidth', 2);  % Mark carrier

% Magnitude spectrum of deformed fringes
subplot(1, 3, 2);
imagesc(u_norm(1,:), v_norm(:,1), log(abs(F_def) + 1));
title('FFT Magnitude - Deformed');
xlabel('u (cycles/pixel)'); ylabel('v (cycles/pixel)');
axis equal tight;
colorbar;
hold on;
plot(f0, 0, 'r*', 'MarkerSize', 10, 'LineWidth', 2);

% Applied filter
subplot(1, 3, 3);
imagesc(u_norm(1,:), v_norm(:,1), filter);
title('Bandpass Filter');
xlabel('u (cycles/pixel)'); ylabel('v (cycles/pixel)');
axis equal tight;
colorbar;

% Figure 3: Phase Error Analysis
figure('Position', [50, 150, 1200, 400]);

% Recovered phase difference
subplot(1, 3, 1);
surf(x, y, phase_diff, 'EdgeColor', 'none');
title('Recovered Phase Difference');
xlabel('X'); ylabel('Y'); zlabel('Phase (rad)');
view(45, 30);
colorbar;

% Phase error
subplot(1, 3, 2);
phase_error = object_phase - phase_diff;
imagesc(phase_error);
title('2D Phase Error Map');
xlabel('X (pixels)'); ylabel('Y (pixels)');
axis equal tight;
colorbar;
colormap(gca, 'jet');

% Center profile comparison
subplot(1, 3, 3);
center_row = round(N/2);
plot(1:N, object_phase(center_row, :), 'b-', 'LineWidth', 2); hold on;
plot(1:N, phase_diff(center_row, :), 'r--', 'LineWidth', 2);
xlabel('X (pixels)'); ylabel('Phase (rad)');
title('Center Profile Comparison');
legend('True', 'Recovered', 'Location', 'best');
grid on;

%% 6. Save results (optional)
% saveas(gcf, ['psp_results_', object_name, '.png'], 'png');

fprintf('\n=== Reconstruction Complete ===\n');
fprintf('Object: %s\n', object_name);
fprintf('Phase RMSE: %.4f rad\n', rmse_phase);
fprintf('Max Phase Error: %.4f rad\n', max_error_phase);
fprintf('==============================\n');
