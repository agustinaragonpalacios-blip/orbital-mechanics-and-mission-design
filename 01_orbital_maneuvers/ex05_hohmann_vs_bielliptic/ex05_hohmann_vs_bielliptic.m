%% =========================================================================
%  EX05: HOHMANN VS. BI-ELLIPTIC ORBITAL TRANSFERS (CISLUNAR & SOI)
%  =========================================================================
%  Compares two-impulse Hohmann transfers and three-impulse Bi-elliptic
%  transfers from a 300 km circular LEO to:
%    1. Lunar orbital radius (r2 = 384,400 km, ratio R = r2/r1 ~ 57.6 > 15.58)
%    2. Earth Sphere of Influence (r2 = 930,000 km)
%  Includes Delta-V vs. Time-of-Flight (ToF) parametric trade-off analysis.
%  =========================================================================

clear; clc; close all;

%% 1. Constants & Orbital Radii
mu      = 398600.5; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137; % Earth equatorial radius [km]

h1      = 300;      % Initial circular LEO altitude [km]
r1      = R_earth + h1;
r2_moon = 384400;   % Mean Earth-Moon distance [km]
r2_soi  = 930000;   % Earth Sphere of Influence (SOI) radius [km]
rq_nom  = 900000;   % Nominal intermediate apogee for Bi-elliptic transfer [km]

%% 2. Transfer Computations
[dV1_L, dV2_L, dVtot_L, tof_L] = hohmann_transfer(r1, r2_moon, mu);
[dV1_S, dV2_S, dVtot_S, tof_S] = hohmann_transfer(r1, r2_soi, mu);
[dV1_B, dV2_B, dV3_B, dVtot_B, tof_B] = bielliptic_transfer(r1, r2_moon, rq_nom, mu);

fprintf('=== 1. HOHMANN TRANSFER TO LUNAR ORBIT (r2 = %.0f km) ===\n', r2_moon);
fprintf('Delta-V1 = %.6f km/s | Delta-V2 = %.6f km/s\n', dV1_L, dV2_L);
fprintf('Total Delta-V = %.6f km/s | ToF = %.2f days\n\n', dVtot_L, tof_L / 86400);

fprintf('=== 2. HOHMANN TRANSFER TO EARTH SOI (r2 = %.0f km) ===\n', r2_soi);
fprintf('Delta-V1 = %.6f km/s | Delta-V2 = %.6f km/s\n', dV1_S, dV2_S);
fprintf('Total Delta-V = %.6f km/s | ToF = %.2f days\n\n', dVtot_S, tof_S / 86400);

fprintf('=== 3. BI-ELLIPTIC TRANSFER TO LUNAR ORBIT (rq = %.0f km) ===\n', rq_nom);
fprintf('Delta-V1 = %.6f km/s | Delta-V2 = %.6f km/s | |Delta-V3| = %.6f km/s\n', dV1_B, dV2_B, abs(dV3_B));
fprintf('Total Delta-V = %.6f km/s | ToF = %.2f days\n', dVtot_B, tof_B / 86400);
fprintf('Savings vs. Hohmann: %.4f km/s (%.2f%%), at +%.1f days extra ToF\n', ...
        dVtot_L - dVtot_B, 100 * (dVtot_L - dVtot_B) / dVtot_L, (tof_B - tof_L) / 86400);

%% 3. Parametric Sweep: Bi-Elliptic Intermediate Apogee (rq / r2)
rq_ratio  = linspace(1.0, 5.0, 200);
dV_sweep  = zeros(size(rq_ratio));
tof_sweep = zeros(size(rq_ratio));

for k = 1:numel(rq_ratio)
    [~, ~, ~, dV_sweep(k), tof_sweep(k)] = bielliptic_transfer(r1, r2_moon, rq_ratio(k) * r2_moon, mu);
end

%% 4. Visualization: Transfer Geometry & Delta-V vs. ToF Trade-Off
fig = figure('Color', 'w', 'Position', [80, 100, 1160, 490]);

% Left panel: 2D Orbital Transfer Geometry
subplot(1, 2, 1); hold on;
th_full = linspace(0, 2*pi, 400);
th_half = linspace(0, pi, 300);

% Target lunar orbit & Earth marker
plot(r2_moon*cos(th_full)/1e5, r2_moon*sin(th_full)/1e5, 'k--', 'LineWidth', 1.2);
plot(0, 0, 'bo', 'MarkerSize', 7, 'MarkerFaceColor', [0.2 0.5 0.85]);

% Hohmann transfer ellipse (0 -> pi)
a_h = (r1 + r2_moon) / 2; e_h = (r2_moon - r1) / (r2_moon + r1);
r_h = a_h * (1 - e_h^2) ./ (1 + e_h * cos(th_half));
plot(r_h.*cos(th_half)/1e5, r_h.*sin(th_half)/1e5, 'b-', 'LineWidth', 2.0);

% Bi-elliptic 1st ellipse (0 -> pi) and 2nd ellipse (pi -> 2*pi)
a1 = (r1 + rq_nom) / 2; e1 = (rq_nom - r1) / (rq_nom + r1);
r_b1 = a1 * (1 - e1^2) ./ (1 + e1 * cos(th_half));
plot(r_b1.*cos(th_half)/1e5, r_b1.*sin(th_half)/1e5, 'r-', 'LineWidth', 1.8);

th_half2 = linspace(pi, 2*pi, 300);
a2 = (rq_nom + r2_moon) / 2; e2 = (rq_nom - r2_moon) / (rq_nom + r2_moon);
r_b2 = a2 * (1 - e2^2) ./ (1 + e2 * cos(th_half2));
plot(r_b2.*cos(th_half2)/1e5, r_b2.*sin(th_half2)/1e5, 'm-', 'LineWidth', 1.8);

% Burn locations
plot(r1/1e5, 0, 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'y');
plot(-rq_nom/1e5, 0, 'r^', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
plot(r2_moon/1e5, 0, 'ms', 'MarkerSize', 8, 'MarkerFaceColor', 'm');

axis equal; grid on;
xlabel('X [10^5 km]'); ylabel('Y [10^5 km]');
title('Cislunar Transfer Geometry (Hohmann vs. Bi-Elliptic)');
legend('Lunar Orbit (r_2)', 'Earth + LEO (r_1)', 'Hohmann Transfer', ...
       'Bi-Elliptic Leg 1 (r_1 \rightarrow r_q)', 'Bi-Elliptic Leg 2 (r_q \rightarrow r_2)', ...
       '\DeltaV_1 (LEO)', '\DeltaV_2 (r_q)', '\DeltaV_3 (Lunar Orbit)', 'Location', 'southwest');

% Right panel: Delta-V vs. Time-of-Flight Trade-Off
subplot(1, 2, 2);
yyaxis left;
plot(rq_ratio, dV_sweep, 'b-', 'LineWidth', 2.0); hold on;
yline(dVtot_L, 'b--', 'Hohmann Baseline', 'LineWidth', 1.3, 'LabelHorizontalAlignment', 'right');
plot(rq_nom / r2_moon, dVtot_B, 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
ylabel('Total \DeltaV [km/s]');

yyaxis right;
plot(rq_ratio, tof_sweep / 86400, 'r-', 'LineWidth', 2.0);
plot(rq_nom / r2_moon, tof_B / 86400, 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
ylabel('Time of Flight [days]');

xlabel('Intermediate Apogee Ratio (r_q / r_2) [-]');
title('Bi-Elliptic Mission Trade-Off: \DeltaV Savings vs. Flight Time');
grid on;
legend('Bi-Elliptic \DeltaV', 'Hohmann \DeltaV', 'Nominal r_q (900k km)', ...
       'Bi-Elliptic ToF', 'Nominal ToF', 'Location', 'east');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex05_hohmann_vs_bielliptic.png'), 'Resolution', 200);

%% Local Helper Functions
function [dV1, dV2, dVtot, tof] = hohmann_transfer(r1, r2, mu)
    a_t   = (r1 + r2) / 2;
    dV1   = sqrt(mu * (2/r1 - 1/a_t)) - sqrt(mu / r1);
    dV2   = sqrt(mu / r2) - sqrt(mu * (2/r2 - 1/a_t));
    dVtot = abs(dV1) + abs(dV2);
    tof   = pi * sqrt(a_t^3 / mu);
end

function [dV1, dV2, dV3, dVtot, tof] = bielliptic_transfer(r1, r2, rq, mu)
    a1    = (r1 + rq) / 2;
    a2    = (rq + r2) / 2;
    dV1   = sqrt(mu * (2/r1 - 1/a1)) - sqrt(mu / r1);
    dV2   = sqrt(mu * (2/rq - 1/a2)) - sqrt(mu * (2/rq - 1/a1));
    dV3   = sqrt(mu / r2) - sqrt(mu * (2/r2 - 1/a2));
    dVtot = abs(dV1) + abs(dV2) + abs(dV3);
    tof   = pi * sqrt(a1^3 / mu) + pi * sqrt(a2^3 / mu);
end