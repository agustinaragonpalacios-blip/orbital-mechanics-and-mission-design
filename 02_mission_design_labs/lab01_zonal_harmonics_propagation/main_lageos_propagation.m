%% =========================================================================
%  LAB 01: HIGH-PRECISION ORBIT PROPAGATION & ZONAL HARMONICS (LAGEOS-1)
%  =========================================================================
%  Numerically propagates the LAGEOS-1 geodetic satellite in ECI using
%  adaptive RK45 (ode45, RelTol=AbsTol=1e-13) under three force models:
%    1. Unperturbed Two-Body Problem (2BP)
%    2. Earth Oblateness (J2)
%    3. Higher-Order Zonal Harmonics (J2 + J3 + J4)
%  Validates 3D position, radial, and velocity errors against JPL Horizons
%  hourly ephemerides (26 days: 2026-Feb-15 00:00 to 2026-Mar-13 00:00).
%  =========================================================================

clear; clc; close all;

%% 1. Resolve Local Paths & Add Force Models
lab_dir = fileparts(mfilename('fullpath'));
if isempty(lab_dir), lab_dir = pwd; end
addpath(fullfile(lab_dir, 'models'));

res_dir = fullfile(lab_dir, 'results');
if ~isfolder(res_dir), mkdir(res_dir); end

%% 2. Physical Constants (Earth EGM / Horizons Reference)
mu      = 398600.435507; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137;      % Earth equatorial radius [km]
J2      =  1082.63e-6;   % Second zonal harmonic [-]
J3      =    -2.52e-6;   % Third zonal harmonic [-]
J4      =    -1.61e-6;   % Fourth zonal harmonic [-]

%% 3. Load JPL Horizons Ephemerides (with Standalone Fallback)
data_candidates = { fullfile(lab_dir, 'data', 'lageos1.txt'), ...
                    fullfile(lab_dir, 'lageos1.txt') };
data_file = '';
for k = 1:numel(data_candidates)
    if isfile(data_candidates{k})
        data_file = data_candidates{k};
        break;
    end
end

has_full_ephem = ~isempty(data_file);
if has_full_ephem
    ephem  = load_horizons_ephemeris(data_file);
    n_pts  = size(ephem, 1);
    n_days = (n_pts - 1) / 24;
    y0     = ephem(1, 1:6)';
    tspan  = (0:(n_pts - 1)) * 3600;
    fprintf('Loaded JPL Horizons ephemeris: %s (%d hourly points, %.1f days)\n\n', ...
            data_file, n_pts, n_days);
else
    warning('lageos1.txt not found in data/. Running 26-day fallback with endpoint validation.');
    n_days = 26;
    tspan  = 0:3600:(n_days * 24 * 3600);
    y0     = [ 9.290136482243726e3; -5.812428617230935e3;  5.637177137819850e3;
               8.807408794123848e-1; -3.117184489747744e0; -4.660233713705377e0 ];
    ref_day_prev = [-8.102460098210337e3,  7.699959057904952e3,  4.997183351273593e3, ...
                     3.022936266567049e0,  6.580611612746579e-2,  4.846669563909327e0];
    ref_day_end  = [ 1.047964344539663e4, -5.659702863441274e3,  3.156863057086704e3, ...
                     2.429856335916634e-1, -2.403147677112229e0, -5.137161382237615e0];
end

%% 4. High-Precision Numerical Integration (ode45)
opts = odeset('RelTol', 1e-13, 'AbsTol', 1e-13);

[~, Y_2bp]  = ode45(@(t, y) eom_two_body(t, y, mu), tspan, y0, opts);
[~, Y_j2]   = ode45(@(t, y) eom_j2(t, y, mu, R_earth, J2), tspan, y0, opts);
[~, Y_j234] = ode45(@(t, y) eom_j2_j3_j4(t, y, mu, R_earth, J2, J3, J4), tspan, y0, opts);

%% 5. Endpoint & Full-Horizon Error Analysis
idx_prev = numel(tspan) - 24; % Day (N - 1)
idx_end  = numel(tspan);      % Day N

if has_full_ephem
    r_true_all = ephem(:, 1:3);
    v_true_all = ephem(:, 4:6);
    ref_prev   = ephem(idx_prev, 1:6);
    ref_end    = ephem(idx_end,  1:6);
else
    ref_prev   = ref_day_prev;
    ref_end    = ref_day_end;
end

models = {'Two-Body (2BP)', 'J2 Perturbed', 'J2 + J3 + J4'};
Y_list = {Y_2bp, Y_j2, Y_j234};

fprintf('=== LAGEOS-1 PROPAGATION ACCURACY SUMMARY (%.0f-DAY HORIZON) ===\n', n_days);
fprintf('%-16s | %-18s | %-18s | %-16s\n', 'Force Model', ...
        sprintf('Day %d Pos Err', round(n_days)-1), ...
        sprintf('Day %d Pos Err', round(n_days)), ...
        sprintf('Day %d |dr| Err', round(n_days)));
fprintf('%s\n', repmat('-', 1, 78));

for m = 1:numel(models)
    Y_cur    = Y_list{m};
    e_pos_p  = norm(Y_cur(idx_prev, 1:3) - ref_prev(1:3));
    e_pos_e  = norm(Y_cur(idx_end,  1:3) - ref_end(1:3));
    e_rad_e  = abs(norm(Y_cur(idx_end, 1:3)) - norm(ref_end(1:3)));
    fprintf('%-16s | %13.3f km   | %13.3f km   | %11.3f km\n', ...
            models{m}, e_pos_p, e_pos_e, e_rad_e);
end

err_2bp_end  = norm(Y_2bp(idx_end, 1:3)  - ref_end(1:3));
err_j2_end   = norm(Y_j2(idx_end, 1:3)   - ref_end(1:3));
err_j234_end = norm(Y_j234(idx_end, 1:3) - ref_end(1:3));
fprintf('\nPosition error reduction (2BP -> J2+J3+J4): %.2f%%\n', ...
        100 * (1 - err_j234_end / err_2bp_end));

%% 6. Visualization 1: Error Evolution vs. JPL Horizons (if full file available)
t_days = tspan / 86400;

if has_full_ephem
    pos_err_2bp  = vecnorm(Y_2bp(:, 1:3)  - r_true_all, 2, 2);
    pos_err_j2   = vecnorm(Y_j2(:, 1:3)   - r_true_all, 2, 2);
    pos_err_j234 = vecnorm(Y_j234(:, 1:3) - r_true_all, 2, 2);

    r_norm_true  = vecnorm(r_true_all, 2, 2);
    rad_err_2bp  = r_norm_true - vecnorm(Y_2bp(:, 1:3),  2, 2);
    rad_err_j2   = r_norm_true - vecnorm(Y_j2(:, 1:3),   2, 2);
    rad_err_j234 = r_norm_true - vecnorm(Y_j234(:, 1:3), 2, 2);

    fig1 = figure('Color', 'w', 'Position', [60, 60, 1220, 760]);

    % (1,1) Unperturbed 2BP Position Error
    subplot(2, 2, 1);
    plot(t_days, pos_err_2bp, 'r-', 'LineWidth', 1.6);
    xlabel('Elapsed Time [days]'); ylabel('3D Position Error [km]');
    title('Unperturbed Two-Body Error vs. Horizons');
    grid on; xlim([0 n_days]);

    % (1,2) Perturbed Position Error (J2 vs J2+J3+J4)
    subplot(2, 2, 2);
    plot(t_days, pos_err_j2, 'b-', 'LineWidth', 1.5); hold on;
    plot(t_days, pos_err_j234, 'g-', 'LineWidth', 1.5);
    xlabel('Elapsed Time [days]'); ylabel('3D Position Error [km]');
    title('Zonal Harmonics Residual Error (J_2 vs. J_2+J_3+J_4)');
    legend('J_2 only', 'J_2 + J_3 + J_4', 'Location', 'northwest');
    grid on; xlim([0 n_days]);

    % (2,1) Radial Magnitude Error
    subplot(2, 2, 3);
    plot(t_days, rad_err_2bp, 'r-', 'LineWidth', 1.1); hold on;
    plot(t_days, rad_err_j234, 'b-', 'LineWidth', 1.3);
    xlabel('Elapsed Time [days]'); ylabel('Radial Error (r_{ref} - r_{sim}) [km]');
    title('Orbital Radius Error: Two-Body vs. J_2+J_3+J_4');
    legend('Two-Body (2BP)', 'J_2 + J_3 + J_4', 'Location', 'best');
    grid on; xlim([0 n_days]);

    % (2,2) Log-Scale Position Error Comparison
    subplot(2, 2, 4);
    semilogy(t_days(2:end), pos_err_2bp(2:end),  'r-',  'LineWidth', 1.7); hold on;
    semilogy(t_days(2:end), pos_err_j2(2:end),   'b-',  'LineWidth', 1.6);
    semilogy(t_days(2:end), pos_err_j234(2:end), 'g--', 'LineWidth', 1.6);
    xlabel('Elapsed Time [days]'); ylabel('3D Position Error [km] (log scale)');
    title('Multi-Order Gravity Model Convergence (Log Scale)');
    legend('Two-Body (2BP)', 'J_2', 'J_2 + J_3 + J_4', 'Location', 'southeast');
    grid on; xlim([0 n_days]);

    sgtitle(sprintf('LAGEOS-1 Orbit Propagation Validation vs. JPL Horizons (%.0f Days)', n_days), ...
            'FontWeight', 'bold');
    exportgraphics(fig1, fullfile(res_dir, 'lab01_zonal_harmonics_validation.png'), 'Resolution', 200);
end

%% 7. Visualization 2: 3D ECI Orbit & Nodal Precession (Day 0 vs. Final Day)
fig2 = figure('Color', 'w', 'Position', [140, 100, 820, 620]);
[xs, ys, zs] = sphere(36);
surf(R_earth*xs, R_earth*ys, R_earth*zs, 'FaceColor', [0.2 0.5 0.85], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.85); hold on;

% Integrate 1 full orbit (~3.75 h) at Day 0 and Final Day with fine resolution for smooth 3D arcs
T_orb = 2 * pi * sqrt((norm(y0(1:3))^3) / mu);
t_arc = linspace(0, T_orb, 200);
[~, arc_d0]  = ode45(@(t, y) eom_j2_j3_j4(t, y, mu, R_earth, J2, J3, J4), t_arc, y0, opts);
[~, arc_end] = ode45(@(t, y) eom_j2_j3_j4(t, y, mu, R_earth, J2, J3, J4), t_arc, Y_j234(end, :)', opts);

plot3(arc_d0(:,1),  arc_d0(:,2),  arc_d0(:,3),  'b-', 'LineWidth', 2.0);
plot3(arc_end(:,1), arc_end(:,2), arc_end(:,3), 'r-', 'LineWidth', 2.0);
plot3(y0(1), y0(2), y0(3), 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot3(Y_j234(end,1), Y_j234(end,2), Y_j234(end,3), 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

axis equal; grid on; view(35, 25);
xlabel('X_{ECI} [km]'); ylabel('Y_{ECI} [km]'); zlabel('Z_{ECI} [km]');
title(sprintf('LAGEOS-1 3D Orbit & J_2 Nodal Precession over %.0f Days', n_days));
legend('Earth', 'Orbit at Day 0', sprintf('Orbit at Day %.0f (J_2+J_3+J_4)', n_days), ...
       'Initial State', 'Final State', 'Location', 'best');



exportgraphics(fig2, fullfile(res_dir, 'lab01_lageos1_3d_orbit.png'), 'Resolution', 200);

%% Local Helper Function
function ephem = load_horizons_ephemeris(filepath)
    raw = importdata(filepath, ',');
    if isstruct(raw)
        ephem = raw.data;
    else
        ephem = raw;
    end
    if size(ephem, 2) < 6
        error('Ephemeris file %s must contain at least 6 numeric columns [x,y,z,vx,vy,vz].', filepath);
    end
    ephem = ephem(:, 1:6);
end