%% =========================================================================
%  LAB 04: INTERPLANETARY EARTH-TO-CERES MISSION DESIGN & PORKCHOP ANALYSIS
%  =========================================================================
%  Designs a direct ballistic transfer from Earth to dwarf planet Ceres
%  using universal-variable Lambert targeting (Type I & Type II arcs):
%    1. Ephemeris propagation & synodic period calculation (Epoch: May 8)
%    2. Reference transfer verification (Departure Day 15, ToF = 200 days)
%    3. 1D Delta-V sensitivity slices & high-resolution Porkchop contour map
%    4. Continuous optimization of Type I and Type II launch windows
%    5. Spacecraft propellant sizing via Tsiolkovsky rocket equation
%    6. Independent 3D heliocentric trajectory verification via ode45
%  =========================================================================

clear; clc; close all;

%% 1. Resolve Local Paths & Output Directory
lab_dir = fileparts(mfilename('fullpath'));
if isempty(lab_dir), lab_dir = pwd; end
addpath(fullfile(lab_dir, 'helpers'));

res_dir = fullfile(lab_dir, 'results');
if ~isfolder(res_dir), mkdir(res_dir); end

%% 2. Heliocentric Constants & Planetary Elements (Epoch: May 8, 00:00 UTC)
mu_sun  = 1.3271283864171489e11; % Sun gravitational parameter [km^3/s^2]
AU_km   = 149597870.7;           % Astronomical Unit [km]
sec_day = 86400.0;
deg2r   = pi / 180;

% Earth heliocentric ecliptic elements
earth = struct( ...
    'a',     1.495558137101570e8, ...
    'e',     1.709790571845707e-2, ...
    'i',     2.885037283751691e-3 * deg2r, ...
    'Omega', 1.471493498184237e2  * deg2r, ...
    'omega', 3.156896130170097e2  * deg2r, ...
    'n',     1.141232553967724e-5 * deg2r, ...
    'M0',    1.225923744470572e2  * deg2r);

% Ceres heliocentric ecliptic elements
ceres = struct( ...
    'a',     4.137171814287574e8, ...
    'e',     7.967669679430493e-2, ...
    'i',     1.058804198063152e1  * deg2r, ...
    'Omega', 8.024859253708159e1  * deg2r, ...
    'omega', 7.330033862831259e1  * deg2r, ...
    'n',     2.480407944008631e-6 * deg2r, ...
    'M0',    2.675535951050246e2  * deg2r);

T_earth = (2 * pi / earth.n) / sec_day; % [days]
T_ceres = (2 * pi / ceres.n) / sec_day; % [days]
T_syn   = 1 / abs(1 / T_earth - 1 / T_ceres);

fprintf('=== 1. ORBITAL PERIODS & SYNODIC CYCLE ===\n');
fprintf('Earth Period:   %.2f days | Ceres Period: %.2f days\n', T_earth, T_ceres);
fprintf('Synodic Period: %.2f days (%.2f years)\n\n', T_syn, T_syn / 365.25);

%% 3. Baseline Verification Case (Departure Day 15, ToF = 200 days, Long-Way)
day_ref = 15;
tof_ref = 200;

[rE_ref, vE_ref, nuE_ref] = coe_to_rv_at_day(earth, day_ref, mu_sun);
[rC_ref, vC_ref, nuC_ref] = coe_to_rv_at_day(ceres, day_ref + tof_ref, mu_sun);
[vL1_ref, vL2_ref]        = lambert_universal(rE_ref, rC_ref, tof_ref * sec_day, mu_sun, -1);

dV1_ref = norm(vL1_ref - vE_ref);
dV2_ref = norm(vC_ref - vL2_ref);

fprintf('=== 2. BASELINE CHECK (Dep Day %d, ToF = %d days, Long-Way) ===\n', day_ref, tof_ref);
fprintf('Earth nu(15):   %.3f deg | Ceres nu(215): %.3f deg\n', rad2deg(nuE_ref), rad2deg(nuC_ref));
fprintf('Departure dV1:  %.4f km/s | Arrival dV2: %.4f km/s | Total: %.4f km/s\n\n', ...
        dV1_ref, dV2_ref, dV1_ref + dV2_ref);

%% 4. High-Resolution Porkchop Grid (Departure Day 1..365 x ToF 100..1200)
fprintf('Computing 80x80 Earth-Ceres Porkchop grid...\n');
dep_grid = linspace(1, 365, 80);
tof_grid = linspace(100, 1200, 80);
[X_dep, Y_tof] = meshgrid(dep_grid, tof_grid);

Z_dv_short = NaN(size(X_dep));
Z_dv_long  = NaN(size(X_dep));

for i = 1:size(X_dep, 1)
    for j = 1:size(X_dep, 2)
        Z_dv_short(i, j) = total_dv_branch(X_dep(i, j), Y_tof(i, j), +1, earth, ceres, mu_sun);
        Z_dv_long(i, j)  = total_dv_branch(X_dep(i, j), Y_tof(i, j), -1, earth, ceres, mu_sun);
    end
end
Z_dv_min = min(Z_dv_short, Z_dv_long, 'omitnan');

%% 5. Continuous Optimization of Type I (Short-Way) & Type II (Long-Way) Optima
% Seed from grid minima and refine via Nelder-Mead (fminsearch, base MATLAB)
[~, idx_s] = min(Z_dv_short(:), [], 'omitnan');
x0_short   = [X_dep(idx_s), Y_tof(idx_s)];

[~, idx_l] = min(Z_dv_long(:), [], 'omitnan');
x0_long    = [X_dep(idx_l), Y_tof(idx_l)];

opt_cfg = optimset('TolX', 1e-6, 'TolFun', 1e-6, 'Display', 'off');

obj_short = @(x) penalized_dv(x, +1, earth, ceres, mu_sun);
obj_long  = @(x) penalized_dv(x, -1, earth, ceres, mu_sun);

[x_opt_I,  dv_opt_I]  = fminsearch(obj_short, x0_short, opt_cfg);
[x_opt_II, dv_opt_II] = fminsearch(obj_long,  x0_long,  opt_cfg);

if dv_opt_I <= dv_opt_II
    x_best = x_opt_I;  arc_best = +1; arc_label = 'Type I (Short-Way)';
else
    x_best = x_opt_II; arc_best = -1; arc_label = 'Type II (Long-Way)';
end

dep_opt = x_best(1);
tof_opt = x_best(2);

[rE_opt, vE_opt, ~] = coe_to_rv_at_day(earth, dep_opt, mu_sun);
[rC_opt, vC_opt, ~] = coe_to_rv_at_day(ceres, dep_opt + tof_opt, mu_sun);
[vL1_opt, vL2_opt]  = lambert_universal(rE_opt, rC_opt, tof_opt * sec_day, mu_sun, arc_best);

dV1_opt   = norm(vL1_opt - vE_opt); % Heliocentric excess speed at Earth (v_inf,1)
dV2_opt   = norm(vC_opt - vL2_opt); % Heliocentric excess speed at Ceres (v_inf,2)
dVtot_opt = dV1_opt + dV2_opt;

fprintf('\n=== 3. LAUNCH WINDOW OPTIMIZATION RESULTS ===\n');
fprintf('Type I  Optimum (Short-Way): Dep Day %6.2f | ToF = %6.2f d | dV_tot = %.4f km/s\n', ...
        x_opt_I(1), x_opt_I(2), dv_opt_I);
fprintf('Type II Optimum (Long-Way):  Dep Day %6.2f | ToF = %6.2f d | dV_tot = %.4f km/s\n', ...
        x_opt_II(1), x_opt_II(2), dv_opt_II);
fprintf('\nGlobal Optimum (%s):\n', arc_label);
fprintf('  Departure Day = %.2f | ToF = %.2f days (Arrival Day %.2f)\n', ...
        dep_opt, tof_opt, dep_opt + tof_opt);
fprintf('  Earth Departure dV1 = %.4f km/s (C3 = %.2f km^2/s^2)\n', dV1_opt, dV1_opt^2);
fprintf('  Ceres Arrival   dV2 = %.4f km/s\n', dV2_opt);
fprintf('  Total Mission   dV  = %.4f km/s\n\n', dVtot_opt);

%% 6. Spacecraft Propellant Sizing (Tsiolkovsky Rocket Equation)
dV_launcher_cap = 15.0;   % Launcher maximum departure capability [km/s]
m_dry           = 1500.0; % Spacecraft dry mass [kg]
Isp             = 320.0;  % Spacecraft engine specific impulse [s]
g0              = 9.81;   % Standard gravity [m/s^2]

if dV1_opt <= dV_launcher_cap
    dV_sc_kms = dV2_opt;
    launcher_note = sprintf('Launcher covers full Earth departure (%.2f <= %.1f km/s)', ...
                            dV1_opt, dV_launcher_cap);
else
    dV_sc_kms = (dV1_opt - dV_launcher_cap) + dV2_opt;
    launcher_note = sprintf('Launcher cap exceeded; spacecraft covers +%.2f km/s departure deficit', ...
                            dV1_opt - dV_launcher_cap);
end

m_prop = m_dry * (exp((dV_sc_kms * 1000) / (Isp * g0)) - 1);
m_wet  = m_dry + m_prop;

fprintf('=== 4. SPACECRAFT PROPELLANT BUDGET ===\n');
fprintf('Status:               %s\n', launcher_note);
fprintf('Spacecraft Delta-V:   %.4f km/s (%.1f m/s)\n', dV_sc_kms, dV_sc_kms * 1000);
fprintf('Dry / Prop / Wet:     %.1f kg / %.2f kg / %.2f kg (Prop fraction = %.1f%%)\n\n', ...
        m_dry, m_prop, m_wet, 100 * m_prop / m_wet);

%% 7. Independent Numerical Verification of Optimal Transfer (ode45)
opts_ode = odeset('RelTol', 1e-11, 'AbsTol', 1e-11);
t_trans  = linspace(0, tof_opt * sec_day, 300);
[~, Y_trans] = ode45(@(t, y) [y(4:6); -(mu_sun / norm(y(1:3))^3) * y(1:3)], ...
                     t_trans, [rE_opt; vL1_opt], opts_ode);
closure_err_km = norm(Y_trans(end, 1:3)' - rC_opt);

fprintf('=== 5. INDEPENDENT ODE45 TRAJECTORY VERIFICATION ===\n');
fprintf('Lambert Arrival Position Closure Error: %.4f km (over %.2f AU arc)\n', ...
        closure_err_km, norm(rC_opt) / AU_km);

%% 8. Visualization 1: Earth-Ceres Porkchop Plot
Z_plot = Z_dv_min;
Z_plot(Z_plot > 22.5) = NaN; % Keep infeasible high-energy regions clean white

fig1 = figure('Color', 'w', 'Position', [80, 70, 960, 640]);
levels = 14.5:0.5:22.5;
[C_pk, h_pk] = contourf(X_dep, Y_tof, Z_plot, levels, 'LineColor', [0.2 0.2 0.2]);
clabel(C_pk, h_pk, 15:1:22, 'Color', 'k', 'FontSize', 8, 'FontWeight', 'bold');
hold on;

colormap(turbo(numel(levels) - 1));
clim([14.5 22.5]);
cb = colorbar;
cb.Label.String = 'Total \DeltaV = \DeltaV_1 + \DeltaV_2 [km/s]';

plot(x_opt_II(1), x_opt_II(2), 'wp', 'MarkerSize', 14, 'MarkerFaceColor', 'k', 'LineWidth', 1.2);
plot(x_opt_I(1),  x_opt_I(2),  'ws', 'MarkerSize', 10, 'MarkerFaceColor', 'm', 'LineWidth', 1.2);

xlabel('Departure Day (Days Since May 8 Epoch)');
ylabel('Time of Flight, ToF [days]');
title('Earth-to-Ceres Interplanetary Porkchop Plot (Type I & Type II Windows)');
grid on;
legend('Iso-\DeltaV Contours [km/s]', ...
       sprintf('Global Optimum Type II (Day %.1f, ToF %.0fd, %.2f km/s)', x_opt_II(1), x_opt_II(2), dv_opt_II), ...
       sprintf('Fast Optimum Type I (Day %.1f, ToF %.0fd, %.2f km/s)',    x_opt_I(1),  x_opt_I(2),  dv_opt_I), ...
       'Location', 'northwest');

exportgraphics(fig1, fullfile(res_dir, 'lab04_earth_ceres_porkchop.png'), 'Resolution', 200);

%% 9. Visualization 2: 1D Delta-V Sensitivity Slices
tof_slice = 200:5:1000;
dv_tof    = arrayfun(@(tf) min_dv_both(190, tf, earth, ceres, mu_sun), tof_slice);

day_slice = 0:5:1000;
dv_day    = arrayfun(@(d) min_dv_both(d, 700, earth, ceres, mu_sun), day_slice);

fig2 = figure('Color', 'w', 'Position', [70, 80, 1200, 470]);

subplot(1, 2, 1); hold on;
plot(tof_slice, dv_tof, 'b-', 'LineWidth', 1.8);
plot(x_opt_I(2),  dv_opt_I,  'ms', 'MarkerSize', 8, 'MarkerFaceColor', 'm');
plot(x_opt_II(2), dv_opt_II, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
xlabel('Time of Flight, ToF [days]');
ylabel('Total \DeltaV [km/s]');
title('ToF Sensitivity at Departure Day 190 (Type I vs. Type II)');
ylim([10 70]); grid on;
legend('\DeltaV_{min}(190, ToF)', 'Type I Min', 'Type II Min', 'Location', 'northeast');

subplot(1, 2, 2); hold on;
plot(day_slice, dv_day, 'b-', 'LineWidth', 1.8);
xline(dep_opt,         'g--', 'Window 1', 'LineWidth', 1.2);
xline(dep_opt + T_syn, 'r--', sprintf('+T_{syn} (%.0fd)', T_syn), 'LineWidth', 1.2);
xlabel('Departure Day (Days Since Epoch)');
ylabel('Total \DeltaV [km/s]');
title('Synodic Launch Window Periodicity at ToF = 700 Days');
ylim([10 70]); grid on;
legend('\DeltaV_{min}(Day, 700)', '1st Window', 'Next Synodic Cycle', 'Location', 'northeast');

sgtitle('Earth-to-Ceres \DeltaV Sensitivity & 180^\circ Transfer-Plane Singularities', 'FontWeight', 'bold');
exportgraphics(fig2, fullfile(res_dir, 'lab04_dv_sensitivity_slices.png'), 'Resolution', 200);

%% 10. Visualization 3: 3D Heliocentric Ecliptic Transfer Trajectory
t_E_orb = linspace(0, T_earth, 200);
t_C_orb = linspace(0, T_ceres, 300);
orb_E   = zeros(3, numel(t_E_orb));
orb_C   = zeros(3, numel(t_C_orb));
for k = 1:numel(t_E_orb), orb_E(:, k) = coe_to_rv_at_day(earth, t_E_orb(k), mu_sun); end
for k = 1:numel(t_C_orb), orb_C(:, k) = coe_to_rv_at_day(ceres, t_C_orb(k), mu_sun); end

fig3 = figure('Color', 'w', 'Position', [100, 80, 880, 660]); hold on;
plot3(0, 0, 0, 'yo', 'MarkerSize', 14, 'MarkerFaceColor', [1.0 0.78 0.1], 'MarkerEdgeColor', 'k');
plot3(orb_E(1,:)/AU_km, orb_E(2,:)/AU_km, orb_E(3,:)/AU_km, 'b-',  'LineWidth', 1.6);
plot3(orb_C(1,:)/AU_km, orb_C(2,:)/AU_km, orb_C(3,:)/AU_km, 'k--', 'LineWidth', 1.6);
plot3(Y_trans(:,1)/AU_km, Y_trans(:,2)/AU_km, Y_trans(:,3)/AU_km, 'r-', 'LineWidth', 2.4);

plot3(rE_opt(1)/AU_km, rE_opt(2)/AU_km, rE_opt(3)/AU_km, 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot3(rC_opt(1)/AU_km, rC_opt(2)/AU_km, rC_opt(3)/AU_km, 'rs', 'MarkerSize', 9, 'MarkerFaceColor', 'r');

axis equal; grid on; view(35, 28);
xlabel('X_{HEcl} [AU]'); ylabel('Y_{HEcl} [AU]'); zlabel('Z_{HEcl} [AU]');
title(sprintf('Optimal 3D Heliocentric Earth-to-Ceres Transfer (ToF = %.0f d, \\DeltaV = %.2f km/s)', ...
      tof_opt, dVtot_opt));
legend('Sun', 'Earth Orbit (1.00 AU)', 'Ceres Orbit (2.77 AU, i = 10.6^\circ)', ...
       sprintf('Optimal Transfer (%s)', arc_label), ...
       sprintf('Earth Departure (Day %.1f)', dep_opt), ...
       sprintf('Ceres Arrival (Day %.1f)', dep_opt + tof_opt), 'Location', 'best');

exportgraphics(fig3, fullfile(res_dir, 'lab04_heliocentric_transfer_3d.png'), 'Resolution', 200);

%% Local Helper Functions
function dv = total_dv_branch(day, tof_days, arc_sign, earth, ceres, mu_sun)
    [r1, v1, ~] = coe_to_rv_at_day(earth, day, mu_sun);
    [r2, v2, ~] = coe_to_rv_at_day(ceres, day + tof_days, mu_sun);
    [vL1, vL2, ok] = lambert_universal(r1, r2, tof_days * 86400.0, mu_sun, arc_sign);
    if ok
        dv = norm(vL1 - v1) + norm(v2 - vL2);
    else
        dv = NaN;
    end
end

function dv = min_dv_both(day, tof_days, earth, ceres, mu_sun)
    dv1 = total_dv_branch(day, tof_days, +1, earth, ceres, mu_sun);
    dv2 = total_dv_branch(day, tof_days, -1, earth, ceres, mu_sun);
    dv  = min([dv1, dv2], [], 'omitnan');
    if isempty(dv), dv = NaN; end
end

function cost = penalized_dv(x, arc_sign, earth, ceres, mu_sun)
    if x(1) < 1 || x(1) > 365 || x(2) < 100 || x(2) > 1200
        cost = 1e6;
        return;
    end
    dv = total_dv_branch(x(1), x(2), arc_sign, earth, ceres, mu_sun);
    if isnan(dv)
        cost = 1e6;
    else
        cost = dv;
    end
end