%% =========================================================================
%  LAB 05: PROPORTIONAL NAVIGATION (PN) GUIDANCE AGAINST AN EVADING TARGET
%  =========================================================================
%  Analyzes a two-phase 2D intercept using Proportional Navigation (PN):
%    Phase 1 (0 -> t1): Zero-effort constant-bearing collision course against
%                       a constant-velocity horizontal target until target
%                       detects the interceptor at range r1 = 1,000 m.
%    Phase 2 (t1 -> tf): Target initiates a parabolic evasive climb
%                       y_T(x_T) = y_T1 + 0.1*(x_T - x_T1)^2 while the
%                       interceptor tracks via gamma_M_dot = N * lambda_dot.
%  Evaluates nominal gain N = 2.4 and conducts a parametric gain trade-off
%  across N in {1, 2, 2.4, 3, 5} comparing time of flight vs. peak g-load.
%  =========================================================================

clear; clc; close all;

%% 1. Resolve Local Paths & Output Directory
lab_dir = fileparts(mfilename('fullpath'));
if isempty(lab_dir), lab_dir = pwd; end
addpath(fullfile(lab_dir, 'helpers'));

res_dir = fullfile(lab_dir, 'results');
if ~isfolder(res_dir), mkdir(res_dir); end

%% 2. Engagement Parameters
g0    = 9.81;   % Standard gravity [m/s^2]
V_M   = 510.0;  % Interceptor constant speed [m/s]
V_T   = 300.0;  % Target constant speed [m/s]
x0    = 3950.0; % Initial target X position [m]
y0    = 2950.0; % Initial target Y position [m]
r0    = hypot(x0, y0);

N_nom   = 2.4;    % Nominal PN effective navigation ratio [-]
r1      = 1000.0; % Target detection & evasion trigger range [m]
t_check = 19.5;   % Intermediate verification timestamp [s]

%% 3. Phase 1: Analytical Zero-Effort Collision Course (0 <= t <= t1)
gammaT0 = atan2(y0, x0);                   % Initial LOS angle wrt +X [rad]
gammaM0 = asin((V_T / V_M) * sin(gammaT0));% Required lead angle [rad]
V_c     = V_M * cos(gammaM0) - V_T * cos(gammaT0); % Closing speed [m/s]
t_col   = r0 / V_c;                        % Unperturbed collision time [s]

% State at target detection (r = r1 = 1,000 m)
t1         = (r0 - r1) / V_c;
xT1        = x0 + V_T * t1;
yT1        = y0;
thetaM_abs = gammaT0 - gammaM0;            % Absolute missile heading wrt +X
xM1        = V_M * cos(thetaM_abs) * t1;
yM1        = V_M * sin(thetaM_abs) * t1;

gammaT1 = gammaT0;
gammaM1 = gammaM0;
lambda1 = 0.0;

fprintf('=== PHASE 1: CONSTANT-BEARING COLLISION COURSE (n = 0 g) ===\n');
fprintf('Initial Range (r0):        %.2f m\n', r0);
fprintf('Initial Angles:            gammaT0 = %.4f deg | gammaM0 = %.4f deg\n', ...
        rad2deg(gammaT0), rad2deg(gammaM0));
fprintf('Closing Speed / t_col:     Vc = %.4f m/s | t_col = %.4f s\n', V_c, t_col);
fprintf('Detection State (r1=1km):  t1 = %.4f s | T(%.2f, %.2f) m | M(%.2f, %.2f) m\n\n', ...
        t1, xT1, yT1, xM1, yM1);

%% 4. Phase 2: Nominal PN Engagement (N = 2.4) & Parametric Gain Sweep
N_values = [1.0, 2.0, 2.4, 3.0, 5.0];
results  = cell(size(N_values));
tf_vec   = zeros(size(N_values));
nmax_vec = zeros(size(N_values));

for k = 1:numel(N_values)
    results{k}  = simulate_pn_engagement(N_values(k), V_T, V_M, g0, ...
                                         t1, r1, gammaT1, gammaM1, lambda1, xT1, yT1, t_check);
    tf_vec(k)   = results{k}.tf;
    nmax_vec(k) = results{k}.n_max;
end

idx_nom = find(abs(N_values - N_nom) < 1e-9, 1);
res_nom = results{idx_nom};

fprintf('=== PHASE 2: EVASIVE INTERCEPT SUMMARY (NOMINAL N = %.1f) ===\n', N_nom);
fprintf('Checkpoint (t = %.1f s):    r = %.3f m | gammaT = %.3f deg | gammaM = %.3f deg | lambda = %.3f deg\n', ...
        t_check, res_nom.r_chk, rad2deg(res_nom.gammaT_chk), ...
        rad2deg(res_nom.gammaM_chk), rad2deg(res_nom.lambda_chk));
fprintf('Intercept Time / Point:    tf = %.4f s | (x, y) = (%.2f, %.2f) m\n', ...
        res_nom.tf, res_nom.xT_f, res_nom.yT_f);
fprintf('Peak Lateral Load Factor:  |n_max| = %.4f g (signed: %.4f g) at t = %.4f s\n\n', ...
        res_nom.n_max, res_nom.n_signed, res_nom.t_nmax);

fprintf('=== PARAMETRIC PN GAIN SENSITIVITY TABLE ===\n');
fprintf('%-8s | %-12s | %-14s | %-14s | %-16s\n', ...
        'Gain N', 'tf [s]', 't_evade [s]', '|n_max| [g]', 't_nmax [s]');
fprintf('%s\n', repmat('-', 1, 74));
for k = 1:numel(N_values)
    fprintf('%-8.1f | %10.4f   | %12.4f   | %12.4f   | %12.4f\n', ...
            N_values(k), results{k}.tf, results{k}.tf - t1, ...
            results{k}.n_max, results{k}.t_nmax);
end

%% 5. Visualization 1: State Variable Evolution for Nominal Gain (N = 2.4)
fig1 = figure('Color', 'w', 'Position', [80, 60, 920, 720]);

subplot(4, 1, 1);
plot(res_nom.t, res_nom.r, 'b-', 'LineWidth', 1.6); grid on;
ylabel('Range r [m]');
title(sprintf('Phase 2 State Evolution for Nominal Proportional Navigation (N = %.1f)', N_nom));

subplot(4, 1, 2);
plot(res_nom.t, rad2deg(res_nom.gammaT), 'r-', 'LineWidth', 1.6); grid on;
ylabel('\gamma_T [deg]');

subplot(4, 1, 3);
plot(res_nom.t, rad2deg(res_nom.gammaM), 'm-', 'LineWidth', 1.6); grid on;
ylabel('\gamma_M [deg]');

subplot(4, 1, 4);
plot(res_nom.t, rad2deg(res_nom.lambda), 'k-', 'LineWidth', 1.6); grid on;
ylabel('LOS \lambda [deg]');
xlabel('Flight Time, t [s]');

exportgraphics(fig1, fullfile(res_dir, 'lab05_nominal_states_n24.png'), 'Resolution', 200);

%% 6. Visualization 2: Load Factor Profiles & Design Trade-Off (|n_max| vs. tf)
colors = lines(numel(N_values));
fig2   = figure('Color', 'w', 'Position', [60, 80, 1220, 490]);

% Left panel: Signed Load Factor Time Histories
subplot(1, 2, 1); hold on; grid on;
for k = 1:numel(N_values)
    plot(results{k}.t, results{k}.n, 'Color', colors(k, :), 'LineWidth', 1.8, ...
         'DisplayName', sprintf('N = %.1f (peak %.1f g)', N_values(k), results{k}.n_max));
    plot(results{k}.t_nmax, results{k}.n_signed, 'o', 'Color', colors(k, :), ...
         'MarkerFaceColor', colors(k, :), 'MarkerSize', 6, 'HandleVisibility', 'off');
end
yline(0, 'k:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
xlabel('Flight Time, t [s]');
ylabel('Signed Lateral Load Factor, n_M(t) [g]');
title('Lateral Acceleration History During Target Evasion');
xlim([floor(t1), ceil(max(tf_vec))]);
legend('Location', 'southeast');

% Right panel: PN Gain Trade-Off (Peak g-Load vs. Intercept Time)
subplot(1, 2, 2);
yyaxis left;
plot(N_values, nmax_vec, 'r-o', 'LineWidth', 2.0, 'MarkerFaceColor', 'r', 'MarkerSize', 7);
ylabel('Peak Lateral Load Factor, |n_{max}| [g]');

yyaxis right;
plot(N_values, tf_vec, 'b-s', 'LineWidth', 2.0, 'MarkerFaceColor', 'b', 'MarkerSize', 7);
ylabel('Total Intercept Time, t_f [s]');

xlabel('Proportional Navigation Gain, N [-]');
title('PN Guidance Trade-Off: Structural Load vs. Time to Intercept');
grid on;
legend('Peak Load |n_{max}| [g]', 'Intercept Time t_f [s]', 'Location', 'north');

sgtitle('Proportional Navigation Gain Sensitivity Analysis (N \in [1, 5])', 'FontWeight', 'bold');
exportgraphics(fig2, fullfile(res_dir, 'lab05_pn_load_factor_tradeoff.png'), 'Resolution', 200);

%% 7. Visualization 3: 2D Engagement Trajectories (Full View + Endgame Zoom)
t_p1  = linspace(0, t1, 250);
xT_p1 = x0 + V_T * t_p1;
yT_p1 = y0 * ones(size(t_p1));
xM_p1 = V_M * cos(thetaM_abs) * t_p1;
yM_p1 = V_M * sin(thetaM_abs) * t_p1;

% Target follows the exact same evasion parabola for all gains (draw up to longest tf)
[~, idx_longest] = max(tf_vec);
xT_ev_full = results{idx_longest}.xT;
yT_ev_full = results{idx_longest}.yT;

fig3 = figure('Color', 'w', 'Position', [60, 70, 1260, 520]);

% Left panel: Full 2D Engagement Geometry
subplot(1, 2, 1); hold on; grid on; axis equal;
plot(xT_p1/1e3, yT_p1/1e3, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Target (Phase 1)');
plot(xM_p1/1e3, yM_p1/1e3, 'k:',  'LineWidth', 1.6, 'DisplayName', 'Missile (Phase 1)');
plot(xT_ev_full/1e3, yT_ev_full/1e3, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Target Evasion Parabola');

for k = 1:numel(N_values)
    plot(results{k}.xM/1e3, results{k}.yM/1e3, 'Color', colors(k, :), 'LineWidth', 1.8, ...
         'DisplayName', sprintf('Missile (N = %.1f)', N_values(k)));
    plot(results{k}.xT_f/1e3, results{k}.yT_f/1e3, '*', 'Color', colors(k, :), ...
         'MarkerSize', 9, 'LineWidth', 1.4, 'HandleVisibility', 'off');
end
plot(xT1/1e3, yT1/1e3, 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'y', 'DisplayName', 'Evasion Start (r_1 = 1 km)');

xlabel('Downrange X [km]'); ylabel('Altitude / Crossrange Y [km]');
title('Full 2D Engagement Trajectory (Phase 1 + Phase 2)');
legend('Location', 'northwest');

% Right panel: Endgame Maneuver Zoom
subplot(1, 2, 2); hold on; grid on; axis equal;
plot(xT_p1/1e3, yT_p1/1e3, 'k--', 'LineWidth', 1.4, 'HandleVisibility', 'off');
plot(xM_p1/1e3, yM_p1/1e3, 'k:',  'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(xT_ev_full/1e3, yT_ev_full/1e3, 'k-', 'LineWidth', 2.2, 'DisplayName', 'Target Evasion Path');

for k = 1:numel(N_values)
    plot(results{k}.xM/1e3, results{k}.yM/1e3, 'Color', colors(k, :), 'LineWidth', 2.0, ...
         'DisplayName', sprintf('N = %.1f (t_f = %.2f s)', N_values(k), results{k}.tf));
    plot(results{k}.xT_f/1e3, results{k}.yT_f/1e3, 'p', 'Color', colors(k, :), ...
         'MarkerFaceColor', colors(k, :), 'MarkerSize', 10, 'HandleVisibility', 'off');
end
plot(xT1/1e3, yT1/1e3, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'y', 'DisplayName', 'Target at t_1');
plot(xM1/1e3, yM1/1e3, 'ks', 'MarkerSize', 8, 'MarkerFaceColor', 'c', 'DisplayName', 'Missile at t_1');

xlim([7.9, 9.25]); ylim([2.2, 4.65]);
xlabel('Downrange X [km]'); ylabel('Altitude / Crossrange Y [km]');
title('Endgame Zoom: Effect of PN Gain on Intercept Curvature');
legend('Location', 'northwest');

sgtitle('Proportional Navigation 2D Intercept Geometries Against Parabolic Target Evasion', ...
        'FontWeight', 'bold');
exportgraphics(fig3, fullfile(res_dir, 'lab05_engagement_trajectories.png'), 'Resolution', 200);