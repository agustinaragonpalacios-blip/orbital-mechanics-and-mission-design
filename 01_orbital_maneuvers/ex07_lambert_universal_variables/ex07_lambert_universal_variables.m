%% =========================================================================
%  EX07: LAMBERT'S PROBLEM SOLVER (UNIVERSAL VARIABLES & STUMPFF FUNCTIONS)
%  =========================================================================
%  Solves the two-point boundary value problem (Lambert's problem) for a
%  prograde Earth transfer orbit given initial and final ECI position
%  vectors (r1, r2) and time of flight (dt), using Bate-Mueller-White /
%  Curtis universal variable formulation with Stumpff functions C(z), S(z).
%  =========================================================================

clear; clc; close all;

%% 1. Problem Inputs
mu      = 398600.435507; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137;      % Earth equatorial radius [km]

r1_vec = [  5500; 10500; 2600]; % Initial ECI position [km]
r2_vec = [-14100;  3000; 7500]; % Target ECI position [km]
dt     = 2 * 3600;              % Time of flight [s] (2 hours)

r1 = norm(r1_vec);
r2 = norm(r2_vec);

%% 2. Prograde Transfer Angle (Delta-Theta)
cross_12 = cross(r1_vec, r2_vec);
zeta     = acos(max(-1, min(1, dot(r1_vec, r2_vec) / (r1 * r2))));

if cross_12(3) >= 0
    dtheta = zeta;
else
    dtheta = 2*pi - zeta;
end

%% 3. Universal Variable Solver (Root-Finding for z)
A = sin(dtheta) * sqrt((r1 * r2) / (1 - cos(dtheta)));

y_fn = @(z) r1 + r2 + A * (z * stumpff_S(z) - 1) / sqrt(stumpff_C(z));
F_fn = @(z) (y_fn(z) / stumpff_C(z))^(3/2) * stumpff_S(z) + A * sqrt(y_fn(z)) - sqrt(mu) * dt;

opts = optimset('TolX', 1e-13, 'Display', 'off');
z_sol = fzero(F_fn, 6.0, opts);

%% 4. Lagrange Coefficients & Terminal Velocity Vectors (v1, v2)
y0     = y_fn(z_sol);
f_coef = 1 - y0 / r1;
g_coef = A * sqrt(y0 / mu);
gdot   = 1 - y0 / r2;

v1_vec = (r2_vec - f_coef * r1_vec) / g_coef;
v2_vec = (gdot * r2_vec - r1_vec) / g_coef;

%% 5. Resulting Transfer Orbit Elements
h_vec = cross(r1_vec, v1_vec);
h_mag = norm(h_vec);
e_vec = (cross(v1_vec, h_vec) / mu) - (r1_vec / r1);
e_mag = norm(e_vec);
eps_e = norm(v1_vec)^2 / 2 - mu / r1;
a     = -mu / (2 * eps_e);

inc_deg = acosd(max(-1, min(1, h_vec(3) / h_mag)));
n_vec   = cross([0; 0; 1], h_vec);
raan    = mod(atan2d(n_vec(2), n_vec(1)), 360);
argp    = mod(atan2d(dot(cross(n_vec, e_vec), h_vec) / h_mag, dot(n_vec, e_vec)), 360);

nu1_rad = acos(max(-1, min(1, dot(e_vec, r1_vec) / (e_mag * r1))));
if dot(r1_vec, v1_vec) < 0, nu1_rad = 2*pi - nu1_rad; end
nu1_deg = rad2deg(nu1_rad);
nu2_deg = mod(nu1_deg + rad2deg(dtheta), 360);

fprintf('=== LAMBERT TRANSFER SOLUTION (PROGRADE, ToF = %.1f h) ===\n', dt / 3600);
fprintf('Transfer Angle (dTheta):   %.4f deg\n', rad2deg(dtheta));
fprintf('Universal Variable (z):    %.8f (y0 = %.3f km)\n', z_sol, y0);
fprintf('Lagrange f / g / gdot:     %.6f / %.3f s / %.6f\n', f_coef, g_coef, gdot);
fprintf('Departure v1 [km/s]:       [%.5f, %.5f, %.5f] (|v1| = %.4f km/s)\n', v1_vec, norm(v1_vec));
fprintf('Arrival   v2 [km/s]:       [%.5f, %.5f, %.5f] (|v2| = %.4f km/s)\n', v2_vec, norm(v2_vec));
fprintf('Transfer Orbit (a, e, i):  a = %.2f km | e = %.5f | i = %.2f deg\n', a, e_mag, inc_deg);
fprintf('Specific Ang. Mom. (h):    %.2f km^2/s\n', h_mag);
fprintf('True Anomalies (nu1->nu2): %.2f deg -> %.2f deg\n', nu1_deg, nu2_deg);

%% 6. 3D ECI Visualization of Lambert Transfer Arc
nu_full = linspace(0, 360, 360);
nu_arc  = linspace(nu1_deg, nu1_deg + rad2deg(dtheta), 200);

orb_full = orbit_points_eci(a, e_mag, inc_deg, raan, argp, nu_full);
orb_arc  = orbit_points_eci(a, e_mag, inc_deg, raan, argp, nu_arc);

fig = figure('Color', 'w', 'Position', [120, 100, 840, 640]);
[xs, ys, zs] = sphere(36);
surf(R_earth*xs, R_earth*ys, R_earth*zs, 'FaceColor', [0.2 0.5 0.85], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.85); hold on;

plot3(orb_full(1,:), orb_full(2,:), orb_full(3,:), 'k--', 'LineWidth', 1.2);
plot3(orb_arc(1,:),  orb_arc(2,:),  orb_arc(3,:),  'r-',  'LineWidth', 2.6);
plot3(r1_vec(1), r1_vec(2), r1_vec(3), 'go', 'MarkerSize', 9, 'MarkerFaceColor', 'g');
plot3(r2_vec(1), r2_vec(2), r2_vec(3), 'ms', 'MarkerSize', 9, 'MarkerFaceColor', 'm');

% Velocity direction arrows (scaled for visibility)
v_scale = 900;
quiver3(r1_vec(1), r1_vec(2), r1_vec(3), v_scale*v1_vec(1), v_scale*v1_vec(2), v_scale*v1_vec(3), ...
        0, 'g', 'LineWidth', 1.8, 'MaxHeadSize', 0.5);
quiver3(r2_vec(1), r2_vec(2), r2_vec(3), v_scale*v2_vec(1), v_scale*v2_vec(2), v_scale*v2_vec(3), ...
        0, 'm', 'LineWidth', 1.8, 'MaxHeadSize', 0.5);

axis equal; grid on; view(35, 25);
xlabel('X_{ECI} [km]'); ylabel('Y_{ECI} [km]'); zlabel('Z_{ECI} [km]');
title(sprintf('Lambert Prograde Transfer Arc (ToF = %.1f h, a = %.0f km, e = %.3f)', dt/3600, a, e_mag));
legend('Earth', 'Full Transfer Ellipse', 'Active 2h Transfer Arc', ...
       'Initial Position r_1', 'Target Position r_2', 'Departure v_1', 'Arrival v_2', 'Location', 'best');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex07_lambert_transfer_3d.png'), 'Resolution', 200);

%% Local Helper Functions
function c = stumpff_C(z)
    if z > 1e-8
        c = (1 - cos(sqrt(z))) / z;
    elseif z < -1e-8
        c = (cosh(sqrt(-z)) - 1) / (-z);
    else
        c = 1/2 - z/24 + z^2/720;
    end
end

function s = stumpff_S(z)
    if z > 1e-8
        s = (sqrt(z) - sin(sqrt(z))) / (z^(3/2));
    elseif z < -1e-8
        s = (sinh(sqrt(-z)) - sqrt(-z)) / ((-z)^(3/2));
    else
        s = 1/6 - z/120 + z^2/5040;
    end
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