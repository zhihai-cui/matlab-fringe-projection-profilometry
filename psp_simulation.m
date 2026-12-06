%% Phase Shifting Profilometry - Synthetic Example (4-Step Phase Shifting)
% --------------------------------------------------------------------------
% Script Name:    psp_simulation.m
% Description:    Demonstrates PSP using 4-step phase shifting algorithm
%                 to extract phase and reconstruct 3D surface.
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
phase_shifts = [0, pi/2, pi, 3*pi/2];  % 4-step phase shifts

% Phase-to-height relation parameters
w = 2*pi*f0;            % Spatial frequency
L = 2.0;                % [m] Distance camera/projector to surface
D = 0.5;                % [m] Distance camera to projector
K = w*D/L;              % Phase-height coefficient

%% 2. Generate Test Objects (Two examples)

% Example A: Gaussian bell (smooth surface)
sigma = 100;
center = [N/2, N/2];
object_gauss = 20 * exp(-((x-center(1)).^2 + (y-center(2)).^2) / (2*sigma^2));

% Example B: Pyramid (sharp features)
object_pyramid = 2 * (1 - abs(x - N/2)/(N/2)) .* (1 - abs(y - N/2)/(N/2));
object_pyramid = max(0, object_pyramid);

% Example C: Combination (two peaks)
object_two_peaks = 2 * (exp(-((x-300).^2 + (y-300).^2) / (2*80^2)) + ...
                         exp(-((x-700).^2 + (y-700).^2) / (2*80^2)));

% Select which object to process
object_choice = 1;  % 1: Gaussian, 2: Pyramid, 3: Two Peaks

switch object_choice
    case 1
        object_phase = object_gauss;
        object_name = 'Gaussian';
    case 2
        object_phase = object_pyramid;
        object_name = 'Pyramid';
    case 3
        object_phase = object_two_peaks;
        object_name = 'Two Peaks';
end
% figure,surf(x,y,object_phase,'EdgeColor', 'none'); colorbar;

%% 3. Generate Reference and Deformed Fringe Patterns

% Reference fringes (without object) for each phase shift
fprintf('Generating reference fringe patterns...\n');
ref_fringes = cell(1, 4);
for i = 1:4
    ref_fringes{i} = cos(k*x + phase_shifts(i));
end

% Deformed fringes (with object phase modulation) for each phase shift
fprintf('Generating deformed fringe patterns...\n');
def_fringes = cell(1, 4);
for i = 1:4
    def_fringes{i} = cos(k*x + object_phase + phase_shifts(i));
end

%% 4. Phase Recovery using 4-Step Phase Shifting Algorithm

fprintf('Recovering phase using 4-step algorithm...\n');

% Calculate wrapped phase for reference
I1_ref = ref_fringes{1};
I2_ref = ref_fringes{2};
I3_ref = ref_fringes{3};
I4_ref = ref_fringes{4};

phase_ref_wrapped = atan2((I4_ref - I2_ref), (I1_ref - I3_ref));

% Calculate wrapped phase for deformed
I1_def = def_fringes{1};
I2_def = def_fringes{2};
I3_def = def_fringes{3};
I4_def = def_fringes{4};

phase_def_wrapped = atan2((I4_def - I2_def), (I1_def - I3_def));

%% 5. Phase Unwrapping

fprintf('Performing phase unwrapping...\n');

% Simple 2D phase unwrapping
phase_ref_unwrapped = unwrap_phase_2d(phase_ref_wrapped);
phase_def_unwrapped = unwrap_phase_2d(phase_def_wrapped);

% Compute phase difference
phase_diff = phase_def_unwrapped - phase_ref_unwrapped;

%% 6. Phase-to-Height Conversion

fprintf('Converting phase to height...\n');
height = phase_diff / K;

% Handle potential division by zero or invalid values
height(isinf(height) | isnan(height)) = 0;

% Calculate error metrics
phase_error = phase_diff - object_phase;
rmse_phase = sqrt(mean(phase_error(:).^2));
max_error_phase = max(abs(phase_error(:)));

%% 7. Results Visualization

% Figure 1: Fringe patterns
figure('Position', [50, 50, 1200, 600]);

% Reference fringes
for i = 1:4
    subplot(2, 4, i);
    imagesc(ref_fringes{i});
    colormap(gca, 'gray');
    title(sprintf('Reference - Step %d', i));
    xlabel('X (pixels)'); ylabel('Y (pixels)');
    axis equal tight;
    colorbar;
end

% Deformed fringes
for i = 1:4
    subplot(2, 4, i+4);
    imagesc(def_fringes{i});
    colormap(gca, 'gray');
    title(sprintf('Deformed - Step %d', i));
    xlabel('X (pixels)'); ylabel('Y (pixels)');
    axis equal tight;
    colorbar;
end

sgtitle(['PSP 4-Step Phase Shifting - ', object_name]);

% Figure 2: Phase error analysis results
figure('Position', [50, 100, 800, 600]);

% Subplot 1: Wrapped phase (deformed)
subplot(2, 2, 1);
imagesc(phase_def_wrapped);
title('Wrapped Phase (Deformed)');
xlabel('X (pixels)'); ylabel('Y (pixels)');
axis equal tight;
colorbar;
colormap(gca, 'jet');

% Subplot 2: Unwrapped phase difference
subplot(2, 2, 2);
surf(x, y, phase_diff, 'EdgeColor', 'none');
title('Unwrapped Phase Difference');
xlabel('X'); ylabel('Y'); zlabel('Phase (rad)');
view(45, 30);
colorbar;

% Subplot 3: Phase error map
subplot(2, 2, 3);
imagesc(phase_error);
title(sprintf('Phase Error Map (RMSE: %.3f rad)', rmse_phase));
xlabel('X (pixels)'); ylabel('Y (pixels)');
axis equal tight;
colorbar;
colormap(gca, 'jet');

% Subplot 4: Center profile comparison (horizontal)
subplot(2, 2, 4);
center_row = round(N/2);
plot(1:N, object_phase(center_row, :), 'b-', 'LineWidth', 2); hold on;
plot(1:N, phase_diff(center_row, :), 'r--', 'LineWidth', 2);
xlabel('X (pixels)'); ylabel('Phase (rad)');
title('Horizontal Center Profile');
legend('True', 'Recovered', 'Location', 'best');
grid on;

sgtitle(['PSP Reconstruction Results - ', object_name]);


% Figure 3: 3D comparison view
figure('Position', [50, 200, 700, 500]);

surf(x, y, phase_diff, 'EdgeColor', 'none');
title('Recovered Phase');
xlabel('X'); ylabel('Y'); zlabel('Phase');
view(45, 30);
colormap(gca, 'jet');
colorbar;

%% 8. Save results (optional)
% saveas(gcf, ['psp_results_', object_name, '.png'], 'png');

fprintf('\n=== Reconstruction Complete ===\n');
fprintf('Object: %s\n', object_name);
fprintf('Phase RMSE: %.4f rad\n', rmse_phase);
fprintf('Max Phase Error: %.4f rad\n', max_error_phase);
fprintf('==============================\n');

%% Helper Functions

function phase_unwrapped = unwrap_phase_2d(phase_wrapped)
% Simple 2D phase unwrapping by sequential 1D unwrapping
% First unwrap along rows, then along columns

    phase_unwrapped = unwrap(phase_wrapped, [], 2);  % Unwrap along rows
    phase_unwrapped = unwrap(phase_unwrapped, [], 1);  % Then along columns
    
end