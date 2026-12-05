%% =========================================================================
%  LAB 02: COPLANAR ORBITAL TRANSFER OPTIMIZATION (1-, 2-, AND 3-IMPULSE)
%  =========================================================================
%  Compares coplanar transfer strategies from a circular orbit (r1 = 14,500
%  km, departure point E at f = 0) to an intersecting elliptical orbit
%  (rp2 = 6,828 km at D, ra2 = 21,500 km at B):
%    1. Single-impulse non-tangential transfers at orbital intersections A, F
%    2. Two-impulse apsidal Hohmann transfers (exterior TH3 & interior TH4)
%    3. Parametric three-impulse bi-elliptic family E -> G(rG) -> D
%  Solves for iso-Delta-V (rG1, rG2) and iso-ToF (rG3, rG4) break-even radii.
%  =========================================================================

clear; clc; close all;

%% 1. Resolve Local Paths & Output Directory
lab_dir = fileparts(mfilename('fullpath'));
if isempty(lab_dir), lab_dir = pwd; end
addpath(fullfile(lab_dir, 'helpers'));

res_dir = fullfile(lab_dir, 'results');
if ~isfolder(res_dir), mkdir(res_dir); end

%% 2. Physical Constants & Orbit Definitions
mu      = 398600.435507; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.0;        % Earth equatorial radius [km]

% Orbit 1: Circular
r1 = 14500;              % [km]
v1 = sqrt(mu / r1);      % Circular orbital speed [km/s]
n1 = sqrt(mu / r1^3);    % Mean motion [rad/s]

% Orbit 2: Intersecting Elliptical
rp2 = 6828;              % Perigee radius (h_p = 450 km) [km]
ra2 = 21500;             % Apogee radius [km]
a2  = (rp2 + ra2) / 2;
e2  = (ra2 - rp2) / (ra2 + rp2);
p2  = a2 * (1 - e2^2);
h2  = sqrt(mu * p2);

% Utility anonymous functions
h_ellipse   = @(rp, ra) sqrt(2 * mu * (rp .* ra) ./ (rp + ra));
half_period = @(rp, ra) pi * sqrt(((rp + ra) / 2).^3 / mu);

%% 3. Part A: Single-Impulse Transfers at Orbital Intersections (A & F)
cos_fA = (p2 / r1 - 1) / e2;
fA     = acos(cos_fA);       % First intersection true anomaly [rad]
fF     = 2*pi - fA;          % Second symmetric intersection [rad]

% Local radial/transverse velocity components on Orbit 2 at A and F
v2A_r = (mu / h2) * e2 * sin(fA);
v2A_t = (mu / h2) * (1 + e2 * cos(fA));
v2F_r = (mu / h2) * e2 * sin(fF);
v2F_t = (mu / h2) * (1 + e2 * cos(fF));

% Impulsive burn vectors (Orbit 1 is purely tangential: vr = 0, vt = v1)
dVA_r = v2A_r;  dVA_t = v2A_t - v1;
dVF_r = v2F_r;  dVF_t = v2F_t - v1;

dVA = hypot(dVA_r, dVA_t);
dVF = hypot(dVF_r, dVF_t);

% Flight-path angle change (gamma) and thrust angle wrt local horizon (phi)
gammaA_deg = atan2d(v2A_r, v2A_t);
gammaF_deg = atan2d(v2F_r, v2F_t);
phiA_deg   = atan2d(dVA_r, dVA_t);
phiF_deg   = atan2d(dVF_r, dVF_t);

% Total travel time from E (f=0 on Orbit 1) to D (f=0 on Orbit 2)
tA_ED = (fA / n1) + time_of_flight_kepler(fA, 2*pi, a2, e2, mu);
tF_ED = (fF / n1) + time_of_flight_kepler(fF, 2*pi, a2, e2, mu);

%% 4. Part B: Two-Impulse Apsidal Hohmann Transfers (TH3 & TH4)
% TH3 (Exterior): Burn at E (r1) -> Apogee B (ra2) -> Burn into Orbit 2 -> Coast to D
h_EB   = h_ellipse(r1, ra2);
dV_TH3 = abs(h_EB / r1 - v1) + abs(h2 / ra2 - h_EB / ra2);
tH3_ED = half_period(r1, ra2) + half_period(rp2, ra2);

% TH4 (Interior): Coast E -> C on Orbit 1 -> Burn at C (r1) -> Perigee D (rp2) -> Burn into Orbit 2
h_CD   = h_ellipse(rp2, r1);
dV_TH4 = abs(h_CD / r1 - v1) + abs(h2 / rp2 - h_CD / rp2);
tH4_ED = half_period(r1, r1) + half_period(rp2, r1);

%% 5. Part C: Parametric Bi-Elliptic Family E -> G(rG) -> D & Break-Even Radii
dV_BE_fn = @(rg) delta_v_bielliptic(rg, r1, rp2, h2, mu);
t_BE_fn  = @(rg) half_period(r1, rg) + half_period(rp2, rg);

% Boundary verification: rG = ra2 recovers TH3; rG = r1 recovers TH4
check_TH3 = dV_BE_fn(ra2);
check_TH4 = dV_BE_fn(r1);

% Iso-Delta-V radii (where dV_BE(rG) == dV_A)
rg1     = fzero(@(rg) dV_BE_fn(rg) - dVA, [R_earth + 1, r1 - 1]);
rg2     = fzero(@(rg) dV_BE_fn(rg) - dVA, [ra2 + 1, 100000]);
tBE_rg1 = t_BE_fn(rg1);
tBE_rg2 = t_BE_fn(rg2);

% Iso-Time radii (where t_BE(rG) == tA_ED and tF_ED)
rg3      = fzero(@(rg) t_BE_fn(rg) - tA_ED, [r1, 25000]);
rg4      = fzero(@(rg) t_BE_fn(rg) - tF_ED, [r1, 25000]);
dVBE_rg3 = dV_BE_fn(rg3);
dVBE_rg4 = dV_BE_fn(rg4);

%% 6. Console Report
fprintf('=== PART A: SINGLE-IMPULSE INTERSECTION TRANSFERS (A & F) ===\n');
fprintf('Intersection Anomalies:    fA = %.4f deg | fF = %.4f deg\n', rad2deg(fA), rad2deg(fF));
fprintf('Delta-V (symmetric):       dVA = %.6f km/s | dVF = %.6f km/s\n', dVA, dVF);
fprintf('Flight-Path Angle Shift:   gammaA = %+.4f deg | gammaF = %+.4f deg\n', gammaA_deg, gammaF_deg);
fprintf('Thrust Angle (local hor.): phiA   = %+.4f deg | phiF   = %+.4f deg\n', phiA_deg, phiF_deg);
fprintf('Total Time (E -> D):       tA = %.2f s (%.2f h) | tF = %.2f s (%.2f h)\n\n', ...
        tA_ED, tA_ED/3600, tF_ED, tF_ED/3600);

fprintf('=== PART B: TWO-IMPULSE HOHMANN TRANSFERS (TH3 & TH4) ===\n');
fprintf('TH3 (Exterior via B=ra2):  dV = %.6f km/s | ToF = %.2f s (%.2f h)\n', dV_TH3, tH3_ED, tH3_ED/3600);
fprintf('TH4 (Interior via C=r1):   dV = %.6f km/s | ToF = %.2f s (%.2f h)\n\n', dV_TH4, tH4_ED, tH4_ED/3600);

fprintf('=== PART C: BI-ELLIPTIC FAMILY & BREAK-EVEN RADII ===\n');
fprintf('Consistency Check:         dV_BE(ra2) = %.6f (TH3) | dV_BE(r1) = %.6f (TH4)\n', check_TH3, check_TH4);
fprintf('Iso-Delta-V (= dVA):       rG1 = %9.2f km (ToF = %.1f s) | rG2 = %9.2f km (ToF = %.1f s)\n', ...
        rg1, tBE_rg1, rg2, tBE_rg2);
fprintf('Iso-Time (= tA, tF):       rG3 = %9.2f km (dV  = %.4f km/s) | rG4 = %9.2f km (dV  = %.4f km/s)\n', ...
        rg3, dVBE_rg3, rg4, dVBE_rg4);

%% 7. Visualization 1: Delta-V and Time-of-Flight Trade-Off Panel
rg_dv  = linspace(R_earth, 100000, 3000);
rg_tof = linspace(R_earth, 25000,  3000);

fig1 = figure('Color', 'w', 'Position', [60, 80, 1220, 500]);

% Left panel: Delta-V vs. rG
subplot(1, 2, 1); hold on;
plot(rg_dv/1e3, dV_BE_fn(rg_dv), 'b-', 'LineWidth', 2.0);
yline(dVA,    'r--', '\DeltaV_A = \DeltaV_F (1-Impulse)', 'LineWidth', 1.3, 'LabelHorizontalAlignment', 'left');
yline(dV_TH4, 'm-.', '\DeltaV_{TH4} (Interior Hohmann)',  'LineWidth', 1.3, 'LabelHorizontalAlignment', 'right');
yline(dV_TH3, 'g--', '\DeltaV_{TH3} (Exterior Hohmann)',  'LineWidth', 1.4, 'LabelHorizontalAlignment', 'right');

plot([r1, ra2]/1e3, [dV_TH4, dV_TH3], 'ks', 'MarkerSize', 7, 'MarkerFaceColor', 'y');
plot([rg1, rg2]/1e3, [dVA, dVA], 'ro', 'MarkerSize', 7, 'MarkerFaceColor', 'r');

xlabel('Intermediate Apsis Radius, r_G [10^3 km]');
ylabel('Total \DeltaV [km/s]');
title('Propulsive Cost: Bi-Elliptic vs. Hohmann & 1-Impulse');
xlim([R_earth/1e3, 100]); ylim([1.0, 4.5]); grid on;
legend('\DeltaV_{BE}(r_G)', '1-Impulse (\DeltaV_A, \DeltaV_F)', ...
       'TH4 (r_G = r_1)', 'TH3 (r_G = r_{a2})', ...
       'Hohmann Cusps', 'Break-even r_{G1}, r_{G2}', 'Location', 'northeast');

% Right panel: Time of Flight (E -> D) vs. rG
subplot(1, 2, 2); hold on;
plot(rg_tof/1e3, t_BE_fn(rg_tof)/3600, 'b-', 'LineWidth', 2.0);
yline(tH3_ED/3600, 'g--', 't_{TH3}', 'LineWidth', 1.3, 'LabelHorizontalAlignment', 'left');
yline(tA_ED/3600,  'r--', 't_A',     'LineWidth', 1.3, 'LabelHorizontalAlignment', 'left');
yline(tF_ED/3600,  'c-.', 't_F',     'LineWidth', 1.4, 'LabelHorizontalAlignment', 'right');
yline(tH4_ED/3600, 'm:',  't_{TH4}', 'LineWidth', 1.6, 'LabelHorizontalAlignment', 'right');

plot([rg3, rg4]/1e3, [tA_ED, tF_ED]/3600, 'ro', 'MarkerSize', 7, 'MarkerFaceColor', 'r');

xlabel('Intermediate Apsis Radius, r_G [10^3 km]');
ylabel('Transfer Time t_{E \rightarrow D} [hours]');
title('Transfer Time Trade-Off (Departure E to Perigee D)');
xlim([R_earth/1e3, 25]); grid on;
legend('t_{BE}(r_G)', 't_{TH3} (Exterior)', 't_A (via A)', ...
       't_F (via F)', 't_{TH4} (Interior)', 'Iso-Time r_{G3}, r_{G4}', 'Location', 'southeast');

sgtitle('Coplanar Circular-to-Elliptical Transfer Optimization (r_1 = 14,500 km \rightarrow 6,828 \times 21,500 km)', ...
        'FontWeight', 'bold');
exportgraphics(fig1, fullfile(res_dir, 'lab02_delta_v_and_tof_tradeoff.png'), 'Resolution', 200);

%% 8. Visualization 2: 2D Orbital & Transfer Geometries
th_full = linspace(0, 2*pi, 400);
th_up   = linspace(0, pi, 200);
th_dn   = linspace(pi, 2*pi, 200);

% Orbit 2 & Transfer ellipses
r_orb2 = p2 ./ (1 + e2 * cos(th_full));
[x_th3, y_th3] = ellipse_arc(r1, ra2, th_up);
[x_th4, y_th4] = ellipse_arc(rp2, r1, th_dn);

rg_demo = 32000; % Representative bi-elliptic apogee for visualization [km]
[x_be1, y_be1] = ellipse_arc(r1, rg_demo, th_up);
[x_be2, y_be2] = ellipse_arc(rp2, rg_demo, th_dn);

fig2 = figure('Color', 'w', 'Position', [120, 80, 860, 660]); hold on;

% Earth to scale
fill(R_earth*cos(th_full)/1e3, R_earth*sin(th_full)/1e3, [0.2 0.5 0.85], 'EdgeColor', 'none');

% Base orbits
plot(r1*cos(th_full)/1e3, r1*sin(th_full)/1e3, 'k-',  'LineWidth', 1.8);
plot(r_orb2.*cos(th_full)/1e3, r_orb2.*sin(th_full)/1e3, 'b-', 'LineWidth', 1.8);

% Transfer legs
plot(x_th3/1e3, y_th3/1e3, 'g--', 'LineWidth', 2.0);
plot(x_th4/1e3, y_th4/1e3, 'm-.', 'LineWidth', 2.0);
plot(x_be1/1e3, y_be1/1e3, 'r:',  'LineWidth', 1.8);
plot(x_be2/1e3, y_be2/1e3, 'r:',  'LineWidth', 1.8, 'HandleVisibility', 'off');

% Key orbital landmarks (E, D, B, C, A, F, G)
pts_x = [r1, rp2, -ra2, -r1, r1*cos(fA), r1*cos(fF), -rg_demo] / 1e3;
pts_y = [0,  0,    0,    0,  r1*sin(fA), r1*sin(fF),  0]       / 1e3;
lbls  = {'  E (Start)', '  D (Target Perigee)', 'B (r_{a2})  ', 'C (-r_1)  ', ...
         ' A (1-Imp)', ' F (1-Imp)', 'G (r_G)'};
plot(pts_x, pts_y, 'ko', 'MarkerSize', 6, 'MarkerFaceColor', 'y', 'HandleVisibility', 'off');
for k = 1:numel(lbls)
    text(pts_x(k), pts_y(k) + 1.1, lbls{k}, 'FontWeight', 'bold', 'FontSize', 9, ...
         'HorizontalAlignment', 'center');
end

axis equal; grid on;
xlabel('X_{pf} [10^3 km]'); ylabel('Y_{pf} [10^3 km]');
title('2D Transfer Architecture: 1-Impulse (A/F), Hohmann (TH3/TH4) & Bi-Elliptic');
legend('Earth (to scale)', 'Initial Circular Orbit 1 (r_1)', 'Target Elliptical Orbit 2', ...
       'TH3 Exterior Leg (E \rightarrow B)', 'TH4 Interior Leg (C \rightarrow D)', ...
       sprintf('Bi-Elliptic Example (r_G = %.0fk km)', rg_demo/1e3), 'Location', 'southwest');

exportgraphics(fig2, fullfile(res_dir, 'lab02_transfer_geometries_2d.png'), 'Resolution', 200);

%% Local Helper Function
function [x, y] = ellipse_arc(rp, ra, nu_vec)
    a = (rp + ra) / 2;
    e = (ra - rp) / (ra + rp);
    p = a * (1 - e^2);
    r = p ./ (1 + e * cos(nu_vec));
    x = r .* cos(nu_vec);
    y = r .* sin(nu_vec);
end