%% =========================================================================
%  EX03: CONIC TRAJECTORY REGIMES (CIRCULAR, ELLIPTICAL, PARABOLIC, HYPERBOLIC)
%  =========================================================================
%  Analyzes all four two-body conic regimes originating from an initial MEO
%  state vector via progressive tangential impulsive burns:
%    1. Circular baseline & Earth surface visibility footprint
%    2. Elliptical orbit (+1 km/s burn) & max flight-path angle (analytical)
%    3. Parabolic escape threshold
%    4. Hyperbolic departure (+3 km/s burn): C3, v_inf, turn angle, asymptotes
%  =========================================================================

clear; clc; close all;

mu      = 398600.5; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137; % Earth equatorial radius [km]

%% 1. Circular Baseline & Earth Coverage
r_sat = [-1.805326766879925e4;  1.203408979125221e4;  2.014512985403903e4]; % [km]
v_sat = [-2.901893277059747e0; -1.347005971693270e0; -1.795663664255599e0]; % [km/s]

r0 = norm(r_sat);
v0 = norm(v_sat);
v_circ = sqrt(mu / r0);
circ_err_pct = 100 * abs(v0 - v_circ) / v0;

% Earth spherical cap visibility
phi_vis = acosd(R_earth / r0);
vis_pct = 50 * (1 - cosd(phi_vis)); % (2*pi*R^2*(1-cos(phi))) / (4*pi*R^2) * 100

fprintf('=== 1. CIRCULAR ORBIT BASELINE ===\n');
fprintf('Initial radius r0:         %.2f km\n', r0);
fprintf('Initial speed / v_circ:    %.4f / %.4f km/s (diff = %.4f%%)\n', v0, v_circ, circ_err_pct);
fprintf('Earth visible surface:     %.2f%% (half-cone = %.2f deg)\n\n', vis_pct, asind(R_earth / r0));

%% 2. Elliptical Orbit (+1.0 km/s Tangential Burn)
v_ell_vec = v_sat * (1 + 1.0 / v0);
v_ell_0   = norm(v_ell_vec);
eps_ell   = v_ell_0^2 / 2 - mu / r0;
a_ell     = -mu / (2 * eps_ell);
h_ell     = norm(cross(r_sat, v_ell_vec));
e_ell     = norm(((v_ell_0^2 - mu/r0)*r_sat - dot(r_sat, v_ell_vec)*v_ell_vec) / mu);

T_ell     = 2 * pi * sqrt(a_ell^3 / mu);
r_per     = a_ell * (1 - e_ell);
r_apo     = a_ell * (1 + e_ell);

% Exact analytical solution for r = a (semi-minor axis tips) and max flight path angle
nu_at_a   = acosd(-e_ell);      % [deg], also symmetric at 360 - nu_at_a
gamma_max = asind(e_ell);       % [deg], occurs precisely at cos(nu) = -e

fprintf('=== 2. ELLIPTICAL ORBIT (+1.0 km/s) ===\n');
fprintf('Semi-major axis (a):       %.2f km (e = %.4f)\n', a_ell, e_ell);
fprintf('Perigee / Apogee:          %.2f / %.2f km\n', r_per, r_apo);
fprintf('Orbital Period:            %.2f hours\n', T_ell / 3600);
fprintf('Max Flight-Path Angle:     %.3f deg (at nu = %.2f deg)\n\n', gamma_max, nu_at_a);

%% 3. Parabolic Escape Threshold
v_esc    = sqrt(2 * mu / r0);
dv_esc   = v_esc - v0;
p_parab  = 2 * r0; % Semi-latus rectum for parabola with perigee r0

fprintf('=== 3. PARABOLIC ESCAPE ===\n');
fprintf('Escape velocity (v_esc):   %.4f km/s\n', v_esc);
fprintf('Required Delta-V:          %.4f km/s\n\n', dv_esc);

%% 4. Hyperbolic Departure (+3.0 km/s Tangential Burn)
v_hyp_vec = v_sat * (1 + 3.0 / v0);
v_hyp_0   = norm(v_hyp_vec);
eps_hyp   = v_hyp_0^2 / 2 - mu / r0;
a_hyp     = abs(-mu / (2 * eps_hyp)); % Positive semi-major axis convention
h_hyp     = norm(cross(r_sat, v_hyp_vec));
e_hyp     = norm(((v_hyp_0^2 - mu/r0)*r_sat - dot(r_sat, v_hyp_vec)*v_hyp_vec) / mu);

b_impact  = a_hyp * sqrt(e_hyp^2 - 1); % Aiming radius (impact parameter) [km]
nu_inf    = acosd(-1 / e_hyp);         % Asymptote true anomaly [deg]
beta_deg  = acosd(1 / e_hyp);          % Asymptote angle [deg]
turn_deg  = 2 * asind(1 / e_hyp);      % Hyperbolic turning angle [deg]
C3        = mu / a_hyp;                % Characteristic energy [km^2/s^2]
v_inf     = sqrt(C3);                  % Hyperbolic excess speed [km/s]
r_114     = (h_hyp^2 / mu) / (1 + e_hyp * cosd(114));

fprintf('=== 4. HYPERBOLIC ESCAPE (+3.0 km/s) ===\n');
fprintf('Eccentricity (e):          %.4f (|a| = %.2f km)\n', e_hyp, a_hyp);
fprintf('Characteristic Energy C3:  %.3f km^2/s^2 (v_inf = %.3f km/s)\n', C3, v_inf);
fprintf('Turning Angle / Impact b:  %.2f deg / %.2f km\n', turn_deg, b_impact);
fprintf('Radius at nu = 114 deg:    %.2f km\n', r_114);

%% 5. 2D Perifocal Comparison Plot of All Four Conic Regimes
th_full = linspace(0, 360, 500);
th_par  = linspace(-122, 122, 400);
th_hyp  = linspace(-(nu_inf - 12), (nu_inf - 12), 400);

r_c = r0 * ones(size(th_full));
r_e = (h_ell^2 / mu) ./ (1 + e_ell * cosd(th_full));
r_p = p_parab ./ (1 + cosd(th_par));
r_h = (h_hyp^2 / mu) ./ (1 + e_hyp * cosd(th_hyp));

fig = figure('Color', 'w', 'Position', [120, 100, 820, 680]);
hold on;

% Earth to scale
th_e = linspace(0, 2*pi, 100);
fill(R_earth*cos(th_e), R_earth*sin(th_e), [0.2 0.5 0.85], 'EdgeColor', 'none');

% Plot conic families
plot(r_c.*cosd(th_full), r_c.*sind(th_full), 'k-',  'LineWidth', 1.6);
plot(r_e.*cosd(th_full), r_e.*sind(th_full), 'b-',  'LineWidth', 1.8);
plot(r_p.*cosd(th_par),  r_p.*sind(th_par),  'g--', 'LineWidth', 1.8);
plot(r_h.*cosd(th_hyp),  r_h.*sind(th_hyp),  'r-',  'LineWidth', 2.0);
plot(r0, 0, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'y'); % Impulsive burn point

% Hyperbolic asymptote reference line (upper branch)
x_center = r0 + a_hyp; % Hyperbola center on +x_pf axis
s_asym   = linspace(0, 1.8e5, 50);
plot(x_center + s_asym*cosd(nu_inf), s_asym*sind(nu_inf), 'r:', 'LineWidth', 1.2);
plot(x_center + s_asym*cosd(nu_inf), -s_asym*sind(nu_inf), 'r:', 'LineWidth', 1.2);

axis equal; grid on;
xlim([-1.6e5, 0.7e5]); ylim([-1.1e5, 1.1e5]);
xlabel('Perifocal X_{pf} [km]'); ylabel('Perifocal Y_{pf} [km]');
title('Two-Body Conic Families from Tangential Impulsive Burns at r_0');
legend('Earth (to scale)', 'Circular (baseline)', 'Elliptical (+1 km/s)', ...
       'Parabolic (escape)', 'Hyperbolic (+3 km/s)', 'Burn Point (Perigee)', ...
       'Hyperbolic Asymptotes', 'Location', 'southwest');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex03_conic_trajectories.png'), 'Resolution', 200);