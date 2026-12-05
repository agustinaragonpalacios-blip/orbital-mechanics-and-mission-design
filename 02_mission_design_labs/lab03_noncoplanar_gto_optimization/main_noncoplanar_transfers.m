%% =========================================================================
%  LAB 03: NON-COPLANAR MANEUVERS & LEO-TO-GEO INCLINATION SPLIT OPTIMIZATION
%  =========================================================================
%  Part 1: Pure plane-change Delta-V comparison between the two opposite
%          nodal crossings (P at nu = 135 deg vs. Q at nu = 315 deg) of an
%          inclined elliptical orbit (rp = 11,340 km, ra = 24,660 km, i = 29.5 deg).
%  Part 2: LEO (h = 410 km, i = 29.5 deg) to Equatorial GEO transfer comparing:
%            (a) Uncombined Hohmann + pure plane change at GEO
%            (b) 100% inclination change combined at LEO perigee (Burn 1)
%            (c) 100% inclination change combined at GEO apogee (Burn 2)
%            (d) Numerically optimized inclination split (i1* at LEO, i2* at GEO)
%  =========================================================================

clear; clc; close all;

%% 1. Resolve Local Paths & Output Directory
lab_dir = fileparts(mfilename('fullpath'));
if isempty(lab_dir), lab_dir = pwd; end
addpath(fullfile(lab_dir, 'helpers'));

res_dir = fullfile(lab_dir, 'results');
if ~isfolder(res_dir), mkdir(res_dir); end

%% 2. Physical Constants
mu          = 398600.435507; % Earth gravitational parameter [km^3/s^2]
R_earth     = 6378.0;        % Earth equatorial radius [km]
T_sidereal  = 86164.1;       % Earth sidereal rotation period [s]

%% 3. Part 1: Elliptical Orbit Nodal Plane Change (Node P vs. Node Q)
r_per1  = 11340;             % Perigee radius [km]
r_apo1  = 24660;             % Apogee radius [km]
a1      = (r_per1 + r_apo1) / 2;
e1      = (r_apo1 - r_per1) / (r_apo1 + r_per1);
i1_ell  = 29.5;              % Orbital inclination to zero out [deg]

theta_P = 135.0;             % First node true anomaly (higher altitude) [deg]
theta_Q = theta_P + 180.0;   % Opposite node true anomaly (lower altitude) [deg]

[dV_P, r_P, vr_P, vt_P] = nodal_plane_change(r_per1, r_apo1, i1_ell, theta_P, mu);
[dV_Q, r_Q, vr_Q, vt_Q] = nodal_plane_change(r_per1, r_apo1, i1_ell, theta_Q, mu);

fprintf('=== PART 1: PURE PLANE CHANGE ON ELLIPTICAL ORBIT (i = %.1f deg) ===\n', i1_ell);
fprintf('Orbit Geometry:            a = %.1f km | e = %.4f\n', a1, e1);
fprintf('Node P (nu = %5.1f deg):   r = %8.2f km | vt = %.4f km/s | dV_P = %.4f km/s\n', ...
        theta_P, r_P, vt_P, dV_P);
fprintf('Node Q (nu = %5.1f deg):   r = %8.2f km | vt = %.4f km/s | dV_Q = %.4f km/s\n', ...
        theta_Q, r_Q, vt_Q, dV_Q);
fprintf('Savings burning at Node P: %.4f km/s (%.2f%% cheaper than Node Q)\n\n', ...
        dV_Q - dV_P, 100 * (1 - dV_P / dV_Q));

%% 4. Part 2: LEO-to-GEO Combined Plane Change & Split Optimization
h_leo   = 410;               % Initial circular LEO altitude [km]
r_leo   = R_earth + h_leo;   % LEO radius [km]
i0_deg  = 29.5;              % Launch site latitude / initial LEO inclination [deg]

r_geo   = (mu * (T_sidereal / (2*pi))^2)^(1/3); % Geostationary radius [km]
v_leo   = sqrt(mu / r_leo);                     % LEO circular speed [km/s]
v_geo   = sqrt(mu / r_geo);                     % GEO circular speed [km/s]

% Geostationary Transfer Orbit (GTO) velocities
h_gto   = sqrt(2 * mu * (r_leo * r_geo) / (r_leo + r_geo));
v_gto_p = h_gto / r_leo;                        % GTO perigee speed [km/s]
v_gto_a = h_gto / r_geo;                        % GTO apogee speed [km/s]

% Baseline (Uncombined): Coplanar Hohmann + separate pure plane change in GEO
dV_hohmann_coplanar = (v_gto_p - v_leo) + (v_geo - v_gto_a);
dV_uncombined       = dV_hohmann_coplanar + 2 * v_geo * sind(i0_deg / 2);

% Strategy A: 100% inclination change at Perigee (Burn 1)
[dV_tot_A, dV1_A, dV2_A] = gto_combined_dv(i0_deg, i0_deg, v_leo, v_gto_p, v_gto_a, v_geo);

% Strategy B: 100% inclination change at Apogee (Burn 2)
[dV_tot_B, dV1_B, dV2_B] = gto_combined_dv(0.0, i0_deg, v_leo, v_gto_p, v_gto_a, v_geo);

% Strategy C: Optimal inclination split between Burn 1 and Burn 2 (fminbnd)
opts = optimset('TolX', 1e-12, 'Display', 'off');
i1_opt = fminbnd(@(x) gto_combined_dv(x, i0_deg, v_leo, v_gto_p, v_gto_a, v_geo), ...
                 0.0, i0_deg, opts);
i2_opt = i0_deg - i1_opt;
[dV_tot_opt, dV1_opt, dV2_opt] = gto_combined_dv(i1_opt, i0_deg, v_leo, v_gto_p, v_gto_a, v_geo);

fprintf('=== PART 2: LEO (410 km, i = %.1f deg) -> EQUATORIAL GEO TRANSFER ===\n', i0_deg);
fprintf('GEO Radius / Speed:        r_GEO = %.2f km | v_GEO = %.4f km/s\n', r_geo, v_geo);
fprintf('GTO Perigee / Apogee Vel:  vp = %.4f km/s | va = %.4f km/s\n\n', v_gto_p, v_gto_a);

fprintf('%-30s | %8s | %8s | %8s | %10s\n', ...
        'Strategy', 'dV1', 'dV2', 'dV_tot', 'vs. Opt');
fprintf('%s\n', repmat('-', 1, 76));
fprintf('%-30s | %8.4f | %8.4f | %8.4f | %+8.4f km/s\n', ...
        'Uncombined (Hohmann + GEO PC)', v_gto_p - v_leo, (v_geo - v_gto_a) + 2*v_geo*sind(i0_deg/2), ...
        dV_uncombined, dV_uncombined - dV_tot_opt);
fprintf('%-30s | %8.4f | %8.4f | %8.4f | %+8.4f km/s\n', ...
        'A: 100% Plane Change at LEO', dV1_A, dV2_A, dV_tot_A, dV_tot_A - dV_tot_opt);
fprintf('%-30s | %8.4f | %8.4f | %8.4f | %+8.4f km/s\n', ...
        'B: 100% Plane Change at GEO', dV1_B, dV2_B, dV_tot_B, dV_tot_B - dV_tot_opt);
fprintf('%-30s | %8.4f | %8.4f | %8.4f | %+8.4f km/s\n', ...
        sprintf('C: Optimal Split (%.2f/%.2f deg)', i1_opt, i2_opt), dV1_opt, dV2_opt, dV_tot_opt, 0.0);

fprintf('\nSavings B (Apogee) vs. A (Perigee): %.4f km/s (%.2f%% reduction)\n', ...
        dV_tot_A - dV_tot_B, 100 * (1 - dV_tot_B / dV_tot_A));
fprintf('Extra savings C (Optimal) vs. B:    %.2f m/s\n', (dV_tot_B - dV_tot_opt) * 1000);

%% 5. Visualization 1: GTO Inclination Split Trade-Off (Full Sweep + Optimal Zoom)
i1_full = linspace(0, i0_deg, 400);
[dV_full, dV1_full, dV2_full] = gto_combined_dv(i1_full, i0_deg, v_leo, v_gto_p, v_gto_a, v_geo);

i1_zoom = linspace(0, 6.0, 300);
dV_zoom = gto_combined_dv(i1_zoom, i0_deg, v_leo, v_gto_p, v_gto_a, v_geo);

fig1 = figure('Color', 'w', 'Position', [60, 80, 1220, 490]);

% Left panel: Full inclination split curve (0 -> 29.5 deg)
subplot(1, 2, 1); hold on;
plot(i1_full, dV_full, 'b-', 'LineWidth', 2.0);
plot(i1_full, dV1_full, 'c--', 'LineWidth', 1.3);
plot(i1_full, dV2_full, 'm-.', 'LineWidth', 1.3);
yline(dV_uncombined, 'k:', 'Uncombined Baseline', 'LineWidth', 1.4, 'LabelHorizontalAlignment', 'left');

plot(i1_opt, dV_tot_opt, 'go', 'MarkerSize', 9, 'MarkerFaceColor', 'g');
plot(0,      dV_tot_B,   'bs', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(i0_deg, dV_tot_A,   'r^', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

xlabel('Inclination Change at Perigee Burn, \Deltai_1 [deg]');
ylabel('\DeltaV [km/s]');
title('LEO \rightarrow GEO Transfer Cost vs. Inclination Split');
xlim([0 i0_deg]); grid on;
legend('\DeltaV_{total}', '\DeltaV_1 (Perigee)', '\DeltaV_2 (Apogee)', ...
       'Uncombined (Hohmann + GEO PC)', ...
       sprintf('Optimal (\\Deltai_1^* = %.2f^\\circ)', i1_opt), ...
       '100% at Apogee (B)', '100% at Perigee (A)', 'Location', 'northwest');

% Right panel: Zoom around the optimal split (0 -> 6 deg)
subplot(1, 2, 2); hold on;
plot(i1_zoom, dV_zoom, 'b-', 'LineWidth', 2.2);
plot(0,      dV_tot_B,   'bs', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(i1_opt, dV_tot_opt, 'go', 'MarkerSize', 9, 'MarkerFaceColor', 'g');
xline(i1_opt, 'g--', sprintf('\\Deltai_1^* = %.2f^\\circ', i1_opt), ...
      'LineWidth', 1.2, 'LabelVerticalAlignment', 'bottom');

text(i1_opt + 0.25, dV_tot_opt + 0.008, ...
     sprintf('Min \\DeltaV = %.4f km/s\n(-%.1f m/s vs. Apogee-Only)', ...
             dV_tot_opt, (dV_tot_B - dV_tot_opt)*1000), ...
     'FontWeight', 'bold', 'Color', [0.05 0.45 0.15]);

xlabel('Inclination Change at Perigee Burn, \Deltai_1 [deg]');
ylabel('Total \DeltaV [km/s]');
title('Zoom Around Optimal Split Region (0^\circ \rightarrow 6^\circ)');
xlim([0 6]); grid on;
legend('\DeltaV_{total}(\Deltai_1)', '100% at Apogee (\Deltai_1 = 0^\circ)', ...
       'Global Minimum (\Deltai_1^*)', 'Location', 'northwest');

sgtitle('Non-Coplanar LEO-to-GEO Mission Optimization (h_{LEO} = 410 km, i_0 = 29.5^\circ)', ...
        'FontWeight', 'bold');
exportgraphics(fig1, fullfile(res_dir, 'lab03_gto_inclination_split.png'), 'Resolution', 200);

%% 6. Visualization 2: 3D Geometries (Part 1 Nodal Comparison & Part 2 GTO->GEO)
fig2 = figure('Color', 'w', 'Position', [70, 80, 1240, 520]);
[xs, ys, zs] = sphere(32);
nu_full = linspace(0, 360, 360);
nu_half = linspace(0, 180, 200);

% Left panel: Part 1 Inclined Elliptical Orbit & Nodes P / Q
subplot(1, 2, 1); hold on;
surf(R_earth*xs/1e3, R_earth*ys/1e3, R_earth*zs/1e3, 'FaceColor', [0.2 0.5 0.85], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.85);

% Set argp = 225 deg so node P (nu=135 deg) lies on +X and Q (nu=315 deg) on -X
argp_p1  = 360 - theta_P;
orb_inc  = orbit_points_eci(a1, e1, i1_ell, 0, argp_p1, nu_full) / 1e3;
orb_eq   = orbit_points_eci(a1, e1, 0,      0, argp_p1, nu_full) / 1e3;

plot3(orb_inc(1,:), orb_inc(2,:), orb_inc(3,:), 'b-',  'LineWidth', 2.0);
plot3(orb_eq(1,:),  orb_eq(2,:),  orb_eq(3,:),  'k--', 'LineWidth', 1.4);
plot3([-r_Q, r_P]/1e3, [0, 0], [0, 0], 'r:', 'LineWidth', 1.3); % Line of nodes

plot3(r_P/1e3,  0, 0, 'go', 'MarkerSize', 9, 'MarkerFaceColor', 'g');
plot3(-r_Q/1e3, 0, 0, 'rs', 'MarkerSize', 9, 'MarkerFaceColor', 'r');

axis equal; grid on; view(35, 22);
xlabel('X_{ECI} [10^3 km]'); ylabel('Y_{ECI} [10^3 km]'); zlabel('Z_{ECI} [10^3 km]');
title('Part 1: Nodal Plane-Change Comparison (P vs. Q)');
legend('Earth', 'Inclined Orbit (i = 29.5^\circ)', 'Equatorial Target (i = 0^\circ)', ...
       'Line of Nodes', sprintf('Node P (\\DeltaV = %.2f km/s)', dV_P), ...
       sprintf('Node Q (\\DeltaV = %.2f km/s)', dV_Q), 'Location', 'southoutside');

% Right panel: Part 2 3D LEO -> GTO -> GEO Transfer
subplot(1, 2, 2); hold on;
surf(R_earth*xs/1e3, R_earth*ys/1e3, R_earth*zs/1e3, 'FaceColor', [0.2 0.5 0.85], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.85);

a_gto = (r_leo + r_geo) / 2;
e_gto = (r_geo - r_leo) / (r_geo + r_leo);

orb_leo = orbit_points_eci(r_leo, 0,     i0_deg, 0, 0, nu_full) / 1e3;
orb_gto = orbit_points_eci(a_gto, e_gto, i2_opt, 0, 0, nu_half) / 1e3;
orb_geo = orbit_points_eci(r_geo, 0,     0,      0, 0, nu_full) / 1e3;

plot3(orb_leo(1,:), orb_leo(2,:), orb_leo(3,:), 'b-',  'LineWidth', 1.8);
plot3(orb_gto(1,:), orb_gto(2,:), orb_gto(3,:), 'r-',  'LineWidth', 2.4);
plot3(orb_geo(1,:), orb_geo(2,:), orb_geo(3,:), 'k--', 'LineWidth', 1.6);

plot3(r_leo/1e3,  0, 0, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
plot3(-r_geo/1e3, 0, 0, 'ms', 'MarkerSize', 9, 'MarkerFaceColor', 'm');

axis equal; grid on; view(38, 24);
xlabel('X_{ECI} [10^3 km]'); ylabel('Y_{ECI} [10^3 km]'); zlabel('Z_{ECI} [10^3 km]');
title('Part 2: 3D Optimal LEO \rightarrow GTO \rightarrow GEO Transfer');
legend('Earth', 'Parking LEO (i = 29.5^\circ)', ...
       sprintf('GTO Leg (i = %.1f^\\circ)', i2_opt), 'Target GEO (i = 0^\circ)', ...
       sprintf('Burn 1 (\\Deltai_1 = %.2f^\\circ)', i1_opt), ...
       sprintf('Burn 2 (\\Deltai_2 = %.2f^\\circ)', i2_opt), 'Location', 'southoutside');

exportgraphics(fig2, fullfile(res_dir, 'lab03_noncoplanar_3d_geometries.png'), 'Resolution', 200);

%% Local Helper Function
function pts = orbit_points_eci(a, e, inc, raan, argp, nu_deg)
    p     = a * (1 - e^2);
    r_mag = p ./ (1 + e * cosd(nu_deg));
    r_pf  = [r_mag .* cosd(nu_deg); r_mag .* sind(nu_deg); zeros(size(nu_deg))];

    R3_W = [cosd(raan), -sind(raan), 0; sind(raan), cosd(raan), 0; 0, 0, 1];
    R1_i = [1, 0, 0; 0, cosd(inc), -sind(inc); 0, sind(inc), cosd(inc)];
    R3_w = [cosd(argp), -sind(argp), 0; sind(argp), cosd(argp), 0; 0, 0, 1];
    pts  = (R3_W * R1_i * R3_w) * r_pf;
end