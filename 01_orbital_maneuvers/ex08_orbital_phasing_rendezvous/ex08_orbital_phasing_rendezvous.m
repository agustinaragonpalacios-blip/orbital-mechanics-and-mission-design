%% =========================================================================
%  EX08: COPLANAR ORBITAL PHASING & RENDEZVOUS MANEUVER (ISS LEO)
%  =========================================================================
%  Computes two-impulse coplanar phasing maneuvers for a chaser spacecraft
%  separated along-track from a target station (ISS, h = 350 km) by 600 km.
%  Evaluates single-revolution phasing (N=1) and multi-revolution trade-offs
%  under strict Delta-V propellant budgets (70 m/s and 20 m/s thresholds).
%  =========================================================================

clear; clc; close all;

%% 1. Target Orbit & Relative Geometry Parameters
mu      = 398600.435507; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137;      % Earth equatorial radius [km]
h_iss   = 350;           % Circular target altitude [km]
r0      = R_earth + h_iss;

arc_sep_km = 600;        % Along-track arc separation [km]
position   = "ahead";    % "ahead" (higher phasing orbit) or "behind" (lower phasing orbit)

T0    = 2 * pi * sqrt(r0^3 / mu); % Target orbital period [s]
v0    = sqrt(mu / r0);            % Target circular speed [km/s]
theta = arc_sep_km / r0;          % Phase angle separation [rad]

if position == "ahead"
    dir_sign = +1; % Chaser enters larger, slower orbit so target catches up
elseif position == "behind"
    dir_sign = -1; % Chaser enters smaller, faster orbit to catch up
else
    error('Invalid relative position. Use "ahead" or "behind".');
end

%% 2. Case A: Single-Revolution Phasing (N = 1)
[tof_1_min, dV_1_ms, h_opp_1] = phasing_maneuver(mu, R_earth, r0, T0, v0, theta, dir_sign, 1);

fprintf('=== 1. SINGLE-REVOLUTION PHASING (N = 1, Chaser %s by %.0f km) ===\n', position, arc_sep_km);
fprintf('Phase Angle (theta):       %.3f deg\n', rad2deg(theta));
fprintf('Transfer Time (ToF):       %.2f min (%.2f hours)\n', tof_1_min, tof_1_min / 60);
fprintf('Total Delta-V:             %.3f m/s\n', dV_1_ms);
fprintf('Opposite Apsis Altitude:   %.2f km\n\n', h_opp_1);

%% 3. Case B: Minimum Revolutions for Delta-V Budget Constraints
budgets = [70, 20]; % [m/s]
N_max   = 1000;

for b = 1:numel(budgets)
    dv_lim = budgets(b);
    N_req  = NaN;
    for N = 1:N_max
        [t_min, dv_ms, h_opp] = phasing_maneuver(mu, R_earth, r0, T0, v0, theta, dir_sign, N);
        if dv_ms <= dv_lim && h_opp > 150 % Atmospheric clearance check (h > 150 km)
            N_req = N;
            t_req = t_min;
            dv_req = dv_ms;
            h_req = h_opp;
            break;
        end
    end
    fprintf('=== BUDGET CONSTRAINT: Delta-V <= %.0f m/s ===\n', dv_lim);
    if ~isnan(N_req)
        fprintf('Feasible: YES | Min Phasing Orbits: N = %d\n', N_req);
        fprintf('Total Delta-V = %.3f m/s | ToF = %.2f min (%.2f h) | Opposite Apsis = %.1f km\n\n', ...
                dv_req, t_req, t_req / 60, h_req);
    else
        fprintf('Feasible: NO within N <= %d orbits\n\n', N_max);
    end
end

%% 4. Parametric Trade-Off Visualization (N = 1 to 15 Phasing Orbits)
N_vec   = 1:15;
dV_vec  = zeros(size(N_vec));
tof_vec = zeros(size(N_vec));
h_vec   = zeros(size(N_vec));

for k = 1:numel(N_vec)
    [tof_vec(k), dV_vec(k), h_vec(k)] = phasing_maneuver(mu, R_earth, r0, T0, v0, theta, dir_sign, N_vec(k));
end

fig = figure('Color', 'w', 'Position', [80, 100, 1140, 470]);

% Left panel: Delta-V & Transfer Time vs. Number of Phasing Orbits
subplot(1, 2, 1);
yyaxis left;
plot(N_vec, dV_vec, 'b-o', 'LineWidth', 1.8, 'MarkerFaceColor', 'b'); hold on;
yline(70, 'g--', '70 m/s Budget', 'LineWidth', 1.3, 'LabelHorizontalAlignment', 'right');
yline(20, 'm--', '20 m/s Budget', 'LineWidth', 1.3, 'LabelHorizontalAlignment', 'right');
ylabel('Total \DeltaV [m/s]');

yyaxis right;
plot(N_vec, tof_vec / 60, 'r-s', 'LineWidth', 1.8, 'MarkerFaceColor', 'r');
ylabel('Total Rendezvous Time [hours]');

xlabel('Number of Phasing Revolutions (N)');
title('Phasing Maneuver Trade-Off: \DeltaV vs. Rendezvous Time');
xlim([1 max(N_vec)]); grid on;
legend('\DeltaV Required', '70 m/s Limit', '20 m/s Limit', 'Time of Flight', 'Location', 'north');

% Right panel: Phasing Orbit Opposite Apsis Altitude vs. N
subplot(1, 2, 2);
plot(N_vec, h_vec, 'k-^', 'LineWidth', 1.8, 'MarkerFaceColor', [0.2 0.5 0.85]); hold on;
yline(h_iss, 'b--', sprintf('Target Circular Orbit (%.0f km)', h_iss), 'LineWidth', 1.3);
xlabel('Number of Phasing Revolutions (N)');
ylabel('Phasing Orbit Opposite Apsis Altitude [km]');
title('Phasing Orbit Apogee Altitude vs. Revolutions');
xlim([1 max(N_vec)]); grid on;
legend('Phasing Apogee Altitude', 'Target ISS Altitude', 'Location', 'northeast');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex08_phasing_rendezvous_tradeoff.png'), 'Resolution', 200);

%% Local Helper Function
function [tof_min, dV_total_ms, h_opposite_km] = phasing_maneuver(mu, R_e, r0, T0, v0, theta, dir_sign, N)
    T_phase       = T0 * (1 + dir_sign * theta / (2 * pi * N));
    a_phase       = (mu * (T_phase / (2 * pi))^2)^(1/3);
    v_phase       = sqrt(mu * (2 / r0 - 1 / a_phase));
    dV_total_ms   = 2 * abs(v_phase - v0) * 1000; % Enter + exit burns [m/s]
    tof_min       = (N * T_phase) / 60;           % Total rendezvous time [min]
    r_opposite    = 2 * a_phase - r0;             % Apogee (if +1) or Perigee (if -1)
    h_opposite_km = r_opposite - R_e;
end