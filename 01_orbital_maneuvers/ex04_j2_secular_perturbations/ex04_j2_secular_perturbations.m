%% =========================================================================
%  EX04: J2 SECULAR PERTURBATIONS (NODAL PRECESSION & APSIDAL ROTATION)
%  =========================================================================
%  Computes first-order J2 secular drift rates (dOmega/dt and domega/dt)
%  from a NORAD Two-Line Element (TLE) set and validates the 27-day
%  analytical prediction against two ECI state vectors (Feb 14 vs. Mar 13).
%  =========================================================================

clear; clc; close all;

%% 1. Physical Constants & TLE Parameters (NORAD 24960)
mu      = 398600.435507; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137;      % Earth equatorial radius [km]
J2      = 1.08263e-3;    % Earth second zonal harmonic [-]
sec_day = 86400;         % Seconds per solar day [s]

inc_deg   = 23.4000;     % Inclination [deg]
raan0_deg = 225.5544;    % RAAN [deg]
ecc       = 0.5915476;   % Eccentricity [-]
argp0_deg = 282.2591;    % Argument of perigee [deg]
M0_deg    = 20.6772;     % Mean anomaly [deg]
n_rev_day = 3.18687672;  % Mean motion [rev/day]

%% 2. Semi-Major Axis & Analytical J2 Secular Rates
n_rad_s = n_rev_day * 2 * pi / sec_day;
a       = (mu / n_rad_s^2)^(1/3); % Semi-major axis [km]
inc_rad = deg2rad(inc_deg);

% First-order J2 secular rates [rad/s]
factor    = sqrt(mu) * J2 * R_earth^2 / ((1 - ecc^2)^2 * a^(7/2));
dRAAN_dt  = -(3/2) * factor * cos(inc_rad);
dargp_dt  =  (3/4) * factor * (5 * cos(inc_rad)^2 - 1);

% Convert to [deg/day]
dRAAN_deg_day = rad2deg(dRAAN_dt) * sec_day;
dargp_deg_day = rad2deg(dargp_dt) * sec_day;

dt_days        = 27;
dRAAN_27d_pred = dt_days * dRAAN_deg_day;
dargp_27d_pred = dt_days * dargp_deg_day;

fprintf('=== ANALYTICAL J2 SECULAR PERTURBATION (27 DAYS) ===\n');
fprintf('Semi-major axis (a):        %.3f km (e = %.6f, i = %.2f deg)\n', a, ecc, inc_deg);
fprintf('Nodal regression (dO/dt):   %.6f deg/day -> 27d: %+.3f deg\n', dRAAN_deg_day, dRAAN_27d_pred);
fprintf('Apsidal rotation (dw/dt):   %.6f deg/day -> 27d: %+.3f deg\n\n', dargp_deg_day, dargp_27d_pred);

%% 3. Validation Against Ephemeris ECI State Vectors (Feb 14 -> Mar 13)
r_feb14 = [ 2.146688922121005e4;  2.873818565578420e3;  6.392451594873551e3]; % [km]
v_feb14 = [-2.264068997818477e0;  2.737781509939860e0; -1.498579218937736e0]; % [km/s]

r_mar13 = [ 1.744235173219405e4;  8.674031840591091e3;  1.825210788700211e3]; % [km]
v_mar13 = [-3.751287915894952e0;  1.878143831379977e0; -1.646493722278485e0]; % [km/s]

[raan_1, argp_1] = rv_to_raan_argp(r_feb14, v_feb14, mu);
[raan_2, argp_2] = rv_to_raan_argp(r_mar13, v_mar13, mu);

% Signed angular differences (robust to 0/360 deg wrap-around)
dRAAN_27d_obs = mod(raan_2 - raan_1 + 180, 360) - 180;
dargp_27d_obs = mod(argp_2 - argp_1 + 180, 360) - 180;

fprintf('=== EPHEMERIS VALIDATION (FEB 14 -> MAR 13) ===\n');
fprintf('RAAN (Feb 14 -> Mar 13):    %.4f deg -> %.4f deg (Obs: %+.4f deg | Err: %.3f deg)\n', ...
        raan_1, raan_2, dRAAN_27d_obs, abs(dRAAN_27d_obs - dRAAN_27d_pred));
fprintf('ArgP (Feb 14 -> Mar 13):    %.4f deg -> %.4f deg (Obs: %+.4f deg | Err: %.3f deg)\n', ...
        argp_1, argp_2, dargp_27d_obs, abs(dargp_27d_obs - dargp_27d_pred));

%% 4. Visualization: Secular Drift Validation & 3D Orbital Precession
t_days    = linspace(0, dt_days, 100);
raan_pred = raan_1 + dRAAN_deg_day * t_days;
argp_pred = argp_1 + dargp_deg_day * t_days;

fig = figure('Color', 'w', 'Position', [100, 100, 1120, 480]);

% Left panel: Analytical J2 trend vs Ephemeris states
subplot(1, 2, 1);
plot(t_days, raan_pred - raan_1, 'b-', 'LineWidth', 1.8); hold on;
plot([0, dt_days], [0, dRAAN_27d_obs], 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(t_days, argp_pred - argp_1, 'r-', 'LineWidth', 1.8);
plot([0, dt_days], [0, dargp_27d_obs], 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
yline(0, 'k:', 'LineWidth', 1);
xlabel('Elapsed Time [days]');
ylabel('Cumulative Angular Drift [deg]');
title('J_2 Secular Perturbation: Analytical vs. Ephemeris');
grid on;
legend('\Delta\Omega (J_2 model)', '\Delta\Omega (Ephemeris)', ...
       '\Delta\omega (J_2 model)', '\Delta\omega (Ephemeris)', 'Location', 'west');

% Right panel: 3D ECI Orbit at Day 0 vs Day 27
subplot(1, 2, 2);
[xs, ys, zs] = sphere(30);
surf(R_earth*xs, R_earth*ys, R_earth*zs, 'FaceColor', [0.2 0.5 0.85], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.85); hold on;

nu_grid = linspace(0, 360, 300);
orb_d0  = orbit_points_eci(a, ecc, inc_deg, raan_1, argp_1, nu_grid);
orb_d27 = orbit_points_eci(a, ecc, inc_deg, raan_2, argp_2, nu_grid);

plot3(orb_d0(1,:),  orb_d0(2,:),  orb_d0(3,:),  'b-',  'LineWidth', 1.8);
plot3(orb_d27(1,:), orb_d27(2,:), orb_d27(3,:), 'r--', 'LineWidth', 1.8);
axis equal; grid on; view(35, 28);
xlabel('X_{ECI} [km]'); ylabel('Y_{ECI} [km]'); zlabel('Z_{ECI} [km]');
title('3D Nodal Precession & Apsidal Rotation (27 Days)');
legend('Earth', 'Orbit at Day 0 (Feb 14)', 'Orbit at Day 27 (Mar 13)', 'Location', 'best');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex04_j2_secular_drift.png'), 'Resolution', 200);

%% Local Helper Functions
function [raan_deg, argp_deg] = rv_to_raan_argp(r, v, mu)
    r = r(:); v = v(:);
    h = cross(r, v);
    n = cross([0; 0; 1], h);
    e_vec = ((norm(v)^2 - mu / norm(r)) * r - dot(r, v) * v) / mu;

    raan_rad = atan2(n(2), n(1));
    argp_rad = atan2(dot(cross(n, e_vec), h) / norm(h), dot(n, e_vec));

    raan_deg = mod(rad2deg(raan_rad), 360);
    argp_deg = mod(rad2deg(argp_rad), 360);
end

function pts = orbit_points_eci(a, e, inc, raan, argp, nu_deg)
    p = a * (1 - e^2);
    r_mag = p ./ (1 + e * cosd(nu_deg));
    r_pf  = [r_mag .* cosd(nu_deg); r_mag .* sind(nu_deg); zeros(size(nu_deg))];

    R3_W = [cosd(raan), -sind(raan), 0; sind(raan), cosd(raan), 0; 0, 0, 1];
    R1_i = [1, 0, 0; 0, cosd(inc), -sind(inc); 0, sind(inc), cosd(inc)];
    R3_w = [cosd(argp), -sind(argp), 0; sind(argp), cosd(argp), 0; 0, 0, 1];
    pts  = (R3_W * R1_i * R3_w) * r_pf;
end