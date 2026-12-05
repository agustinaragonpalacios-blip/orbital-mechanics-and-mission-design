%% =========================================================================
%  EX02: STATE VECTOR <-> CLASSICAL ORBITAL ELEMENTS & KEPLER PROPAGATION
%  =========================================================================
%  Part 1: Converts an ECI state vector (r, v) to Classical Orbital Elements
%          (COE), propagates true anomaly 5 hours forward via Kepler's
%          equation, and validates against JPL Horizons ephemeris.
%  Part 2: Converts NORAD-style mean orbital elements (GEO satellite) into
%          perifocal and Geocentric Equatorial (ECI) state vectors.
%  =========================================================================

clear; clc; close all;

mu      = 398600.5; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137; % Earth equatorial radius [km]

%% PART 1: State Vector (r, v) -> Classical Orbital Elements & Propagation
r_sat = [ 9.846073347928652e3; -1.460287043973743e4; -2.377846729689193e4]; % [km]
v_sat = [ 3.454658108824260e0;  8.326787223652314e-1; 9.198958268917421e-1]; % [km/s]

coe1 = rv_to_coe(r_sat, v_sat, mu);

fprintf('=== PART 1: STATE VECTOR TO COE (MEO SATELLITE) ===\n');
fprintf('Semi-major axis (a):       %.3f km\n', coe1.a);
fprintf('Eccentricity (e):          %.6f\n', coe1.e);
fprintf('Inclination (i):           %.4f deg\n', coe1.i);
fprintf('RAAN (Omega):              %.4f deg\n', coe1.raan);
fprintf('Arg. of Perigee (omega):   %.4f deg\n', coe1.argp);
fprintf('True Anomaly (nu0):        %.4f deg\n', coe1.nu);
fprintf('Orbital Period (T):        %.3f hours\n', coe1.T / 3600);
fprintf('Perigee / Apogee Radius:   %.2f / %.2f km\n', coe1.r_p, coe1.r_a);
fprintf('Time since perigee (tp):   %.2f s\n', coe1.t_p);

% Propagate 5 hours forward using Kepler's equation
dt_sec = 5 * 3600;
M2_deg = mod(coe1.M + coe1.n_deg * dt_sec, 360);
E2_rad = solve_kepler(deg2rad(M2_deg), coe1.e);
nu2_deg = mod(2 * atan2d(sqrt(1 + coe1.e) * sin(E2_rad/2), ...
                         sqrt(1 - coe1.e) * cos(E2_rad/2)), 360);

[r_prop, v_prop] = coe_to_rv(coe1.a, coe1.e, coe1.i, coe1.raan, coe1.argp, nu2_deg, mu);

% Reference Horizons state vector at t0 + 5h
r_hor = [ 1.592637685797589e4;  1.427159775396367e4;  2.046781333132953e4];
v_hor = [-3.084896668161278e0;  9.179541869174099e-1; 1.762175643895998e0];
coe_hor = rv_to_coe(r_hor, v_hor, mu);

fprintf('\n--- Propagation Validation (+5 hours) ---\n');
fprintf('Propagated True Anomaly:   %.4f deg (r = %.2f km)\n', nu2_deg, norm(r_prop));
fprintf('Horizons True Anomaly:     %.4f deg (r = %.2f km)\n', coe_hor.nu, norm(r_hor));
fprintf('Position Difference (2BP): %.2f km (due to J2/perturbations in Horizons)\n\n', norm(r_prop - r_hor));

%% PART 2: NORAD Mean Elements -> ECI State Vector (GEO Satellite)
i_norad    = 0.6294;     % Inclination [deg]
raan_norad = 25.0598;    % RAAN [deg]
e_norad    = 0.0008279;  % Eccentricity [-]
argp_norad = 299.1150;   % Argument of perigee [deg]
M_norad    = 332.1420;   % Mean anomaly [deg]
n_rev_day  = 1.00271944; % Mean motion [rev/day]

n_rad_s    = n_rev_day * 2 * pi / 86400;
T_norad    = 2 * pi / n_rad_s;
a_norad    = (mu / n_rad_s^2)^(1/3);

E_norad    = solve_kepler(deg2rad(M_norad), e_norad);
nu_norad   = mod(2 * atan2d(sqrt(1 + e_norad) * sin(E_norad/2), ...
                            sqrt(1 - e_norad) * cos(E_norad/2)), 360);

[r_geo_eci, v_geo_eci] = coe_to_rv(a_norad, e_norad, i_norad, raan_norad, argp_norad, nu_norad, mu);

fprintf('=== PART 2: NORAD ELEMENTS TO ECI STATE (GEO SATELLITE) ===\n');
fprintf('Semi-major axis (a):       %.3f km (T = %.3f h)\n', a_norad, T_norad / 3600);
fprintf('True Anomaly (nu):         %.4f deg\n', nu_norad);
fprintf('ECI Position [km]:         [%.3f, %.3f, %.3f]\n', r_geo_eci);
fprintf('ECI Velocity [km/s]:       [%.5f, %.5f, %.5f]\n', v_geo_eci);

%% 3. 3D Visualization of Both Orbits in ECI Frame
nu_grid = linspace(0, 360, 360);
orbit1  = zeros(3, numel(nu_grid));
orbit2  = zeros(3, numel(nu_grid));
for k = 1:numel(nu_grid)
    orbit1(:, k) = coe_to_rv(coe1.a, coe1.e, coe1.i, coe1.raan, coe1.argp, nu_grid(k), mu);
    orbit2(:, k) = coe_to_rv(a_norad, e_norad, i_norad, raan_norad, argp_norad, nu_grid(k), mu);
end

fig = figure('Color', 'w', 'Position', [120, 100, 820, 620]);
[xs, ys, zs] = sphere(36);
surf(R_earth*xs, R_earth*ys, R_earth*zs, 'FaceColor', [0.2 0.5 0.85], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.85); hold on;

plot3(orbit1(1,:), orbit1(2,:), orbit1(3,:), 'b-', 'LineWidth', 1.8);
plot3(r_sat(1), r_sat(2), r_sat(3), 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot3(r_prop(1), r_prop(2), r_prop(3), 'gs', 'MarkerSize', 9, 'MarkerFaceColor', 'g');
plot3(r_hor(1), r_hor(2), r_hor(3), 'rx', 'MarkerSize', 10, 'LineWidth', 2);

plot3(orbit2(1,:), orbit2(2,:), orbit2(3,:), 'm--', 'LineWidth', 1.6);
plot3(r_geo_eci(1), r_geo_eci(2), r_geo_eci(3), 'mo', 'MarkerSize', 8, 'MarkerFaceColor', 'm');

axis equal; grid on; view(35, 25);
xlabel('X_{ECI} [km]'); ylabel('Y_{ECI} [km]'); zlabel('Z_{ECI} [km]');
title('3D ECI Orbits: MEO Propagation Validation & NORAD GEO Conversion');
legend('Earth', 'MEO Orbit (Part 1)', 'MEO t_0', 'MEO t_0 + 5h (Kepler)', ...
       'MEO t_0 + 5h (Horizons)', 'GEO Orbit (Part 2)', 'GEO Epoch', 'Location', 'best');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex02_coe_and_kepler_orbits.png'), 'Resolution', 200);

%% Local Helper Functions
function coe = rv_to_coe(r, v, mu)
    r_norm = norm(r); v_norm = norm(v);
    h_vec  = cross(r, v); h = norm(h_vec);
    n_vec  = cross([0; 0; 1], h_vec); n_norm = norm(n_vec);
    e_vec  = ((v_norm^2 - mu/r_norm)*r - dot(r, v)*v) / mu;
    e      = norm(e_vec);

    eps    = v_norm^2 / 2 - mu / r_norm;
    a      = -mu / (2 * eps);
    inc    = acosd(max(-1, min(1, h_vec(3) / h)));

    raan   = acosd(max(-1, min(1, n_vec(1) / n_norm)));
    if n_vec(2) < 0, raan = 360 - raan; end

    argp   = acosd(max(-1, min(1, dot(n_vec, e_vec) / (n_norm * e))));
    if e_vec(3) < 0, argp = 360 - argp; end

    nu     = acosd(max(-1, min(1, dot(e_vec, r) / (e * r_norm))));
    if dot(r, v) < 0, nu = 360 - nu; end

    E_rad  = 2 * atan2(sqrt(1 - e) * sind(nu/2), sqrt(1 + e) * cosd(nu/2));
    E_rad  = mod(E_rad, 2*pi);
    M_deg  = rad2deg(mod(E_rad - e * sin(E_rad), 2*pi));
    T      = 2 * pi * sqrt(a^3 / mu);
    n_deg  = 360 / T;

    coe = struct('a', a, 'e', e, 'i', inc, 'raan', raan, 'argp', argp, ...
                 'nu', nu, 'M', M_deg, 'T', T, 'n_deg', n_deg, ...
                 'r_p', a*(1 - e), 'r_a', a*(1 + e), 't_p', M_deg / n_deg);
end

function [r_eci, v_eci] = coe_to_rv(a, e, inc, raan, argp, nu, mu)
    p = a * (1 - e^2);
    r_mag = p / (1 + e * cosd(nu));
    r_pf  = [r_mag * cosd(nu); r_mag * sind(nu); 0];
    v_pf  = sqrt(mu / p) * [-sind(nu); e + cosd(nu); 0];

    R3_W = [cosd(raan), -sind(raan), 0; sind(raan), cosd(raan), 0; 0, 0, 1];
    R1_i = [1, 0, 0; 0, cosd(inc), -sind(inc); 0, sind(inc), cosd(inc)];
    R3_w = [cosd(argp), -sind(argp), 0; sind(argp), cosd(argp), 0; 0, 0, 1];
    Q    = R3_W * R1_i * R3_w; % Perifocal to ECI

    r_eci = Q * r_pf;
    v_eci = Q * v_pf;
end

function E = solve_kepler(M_rad, e)
    E = fzero(@(x) x - e * sin(x) - M_rad, M_rad);
end