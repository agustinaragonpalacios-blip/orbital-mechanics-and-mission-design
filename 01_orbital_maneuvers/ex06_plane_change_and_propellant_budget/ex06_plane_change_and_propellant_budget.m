%% =========================================================================
%  EX06: ORBITAL PLANE CHANGE MANEUVERS & TSIOLKOVSKY PROPELLANT BUDGET
%  =========================================================================
%  Evaluates spacecraft Delta-V capability via the Tsiolkovsky rocket
%  equation and assesses propellant feasibility for two pure plane-change
%  maneuvers from a circular LEO (h = 350 km, i = 23 deg):
%    Case A: Pure RAAN shift (Delta-Omega = 41 deg) at constant inclination
%    Case B: Pure inclination change (23 deg -> 39 deg) at the equator
%  =========================================================================

clear; clc; close all;

%% 1. Physical Constants & Spacecraft Propulsion Parameters
mu      = 398600.435507; % Earth gravitational parameter [km^3/s^2]
R_earth = 6378.137;      % Earth equatorial radius [km]
g0      = 9.81;          % Standard gravity [m/s^2]

m0        = 2500;        % Initial wet mass [kg]
prop_frac = 0.43;        % Usable propellant mass fraction [-]
Isp       = 385;         % Specific impulse [s]

% Maximum spacecraft Delta-V budget (Tsiolkovsky equation)
mp_avail   = prop_frac * m0;                  % Available propellant [kg]
mf_dry     = m0 - mp_avail;                   % Dry mass [kg]
dV_max_ms  = Isp * g0 * log(m0 / mf_dry);     % [m/s]
dV_max_kms = dV_max_ms / 1000;                % [km/s]

fprintf('=== 1. SPACECRAFT PROPULSION BUDGET ===\n');
fprintf('Wet / Dry Mass:            %.1f / %.1f kg (Propellant = %.1f kg)\n', m0, mf_dry, mp_avail);
fprintf('Maximum Delta-V Budget:    %.4f km/s (%.2f m/s)\n\n', dV_max_kms, dV_max_ms);

%% 2. Initial Circular LEO Parameters
h_orb = 350;                  % Altitude [km]
r_orb = R_earth + h_orb;      % Orbital radius [km]
i0_deg = 23;                  % Initial inclination [deg]
i0_rad = deg2rad(i0_deg);
v_orb  = sqrt(mu / r_orb);    % Circular orbital speed [km/s]

%% 3. Case A: Pure RAAN Change (Delta-Omega = 41 deg, Constant i = 23 deg)
dRAAN_deg = 41;
dRAAN_rad = deg2rad(dRAAN_deg);

% Total plane-change angle (delta) and burn latitude (phi) from spherical trig
delta_A_rad = acos(cos(i0_rad)^2 + sin(i0_rad)^2 * cos(dRAAN_rad));
delta_A_deg = rad2deg(delta_A_rad);
phi_A_deg   = rad2deg(asin((sin(i0_rad)^2 * sin(dRAAN_rad)) / sin(delta_A_rad)));

dV_A_kms    = 2 * v_orb * sin(delta_A_rad / 2);
mp_A        = m0 * (1 - exp(-(dV_A_kms * 1000) / (Isp * g0)));
feasible_A  = mp_A <= mp_avail;

fprintf('=== 2. CASE A: PURE RAAN SHIFT (Delta-Omega = %.1f deg) ===\n', dRAAN_deg);
fprintf('Plane-change angle (delta): %.2f deg | Burn latitude (phi): %.2f deg\n', delta_A_deg, phi_A_deg);
fprintf('Required Delta-V:           %.4f km/s\n', dV_A_kms);
fprintf('Required Propellant:        %.2f kg -> Feasible: %d\n\n', mp_A, feasible_A);

%% 4. Case B: Pure Inclination Change (23 deg -> 39 deg at Equatorial Node)
i_target_deg = 39;
delta_B_deg  = i_target_deg - i0_deg;
delta_B_rad  = deg2rad(delta_B_deg);
phi_B_deg    = 0.0; % Optimal burn at ascending/descending node

dV_B_kms    = 2 * v_orb * sin(delta_B_rad / 2);
mp_B        = m0 * (1 - exp(-(dV_B_kms * 1000) / (Isp * g0)));
feasible_B  = mp_B <= mp_avail;

fprintf('=== 3. CASE B: PURE INCLINATION CHANGE (%.1f deg -> %.1f deg) ===\n', i0_deg, i_target_deg);
fprintf('Plane-change angle (delta): %.2f deg | Burn latitude (phi): %.2f deg\n', delta_B_deg, phi_B_deg);
fprintf('Required Delta-V:           %.4f km/s\n', dV_B_kms);
fprintf('Required Propellant:        %.2f kg -> Feasible: %d\n', mp_B, feasible_B);

%% 5. Visualization: 3D Plane-Change Geometry & Propellant Budget
fig = figure('Color', 'w', 'Position', [80, 100, 1160, 490]);

% Left panel: 3D Orbit Geometry in ECI
subplot(1, 2, 1);
[xs, ys, zs] = sphere(32);
surf(R_earth*xs, R_earth*ys, R_earth*zs, 'FaceColor', [0.2 0.5 0.85], ...
     'EdgeColor', 'none', 'FaceAlpha', 0.85); hold on;

u_grid  = linspace(0, 360, 300);
orb_0   = circular_orbit_eci(r_orb, i0_deg, 0, u_grid);
orb_A   = circular_orbit_eci(r_orb, i0_deg, dRAAN_deg, u_grid);
orb_B   = circular_orbit_eci(r_orb, i_target_deg, 0, u_grid);

plot3(orb_0(1,:), orb_0(2,:), orb_0(3,:), 'k-',  'LineWidth', 2.0);
plot3(orb_A(1,:), orb_A(2,:), orb_A(3,:), 'b--', 'LineWidth', 1.8);
plot3(orb_B(1,:), orb_B(2,:), orb_B(3,:), 'r-.', 'LineWidth', 1.8);

% Intersection burn points
h0 = [0; -sind(i0_deg); cosd(i0_deg)];
hA = [sind(dRAAN_deg)*sind(i0_deg); -cosd(dRAAN_deg)*sind(i0_deg); cosd(i0_deg)];
p_burn_A = r_orb * cross(h0, hA) / norm(cross(h0, hA));
p_burn_B = [r_orb; 0; 0];

plot3(p_burn_A(1), p_burn_A(2), p_burn_A(3), 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot3(p_burn_B(1), p_burn_B(2), p_burn_B(3), 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

axis equal; grid on; view(40, 22);
xlabel('X_{ECI} [km]'); ylabel('Y_{ECI} [km]'); zlabel('Z_{ECI} [km]');
title('3D Pure Plane-Change Maneuver Geometries (LEO 350 km)');
legend('Earth', 'Initial Orbit (i=23^\circ, \Omega=0^\circ)', ...
       'Case A (\Delta\Omega=41^\circ)', 'Case B (i=39^\circ)', ...
       'Case A Burn (\phi=15.3^\circ)', 'Case B Burn (\phi=0^\circ)', 'Location', 'southoutside');

% Right panel: Propellant Requirement vs. Spacecraft Budget
subplot(1, 2, 2);
labels = {'Case A: \Delta\Omega = 41^\circ', 'Case B: \Deltai = 16^\circ'};
mp_vals = [mp_A, mp_B];
b = bar(mp_vals, 0.5, 'FaceColor', 'flat');
b.CData(1, :) = [0.15 0.45 0.80];
b.CData(2, :) = [0.85 0.25 0.20];
hold on;
yline(mp_avail, 'k--', sprintf('Available Propellant (%.0f kg)', mp_avail), ...
      'LineWidth', 1.6, 'LabelHorizontalAlignment', 'left');

for k = 1:2
    text(k, mp_vals(k) + 35, sprintf('%.1f kg\n(%.2f km/s)', mp_vals(k), ...
         (k==1)*dV_A_kms + (k==2)*dV_B_kms), 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end

set(gca, 'XTickLabel', labels);
ylabel('Required Propellant Mass [kg]');
ylim([0, max([mp_vals, mp_avail]) * 1.25]);
title('Propellant Budget Feasibility Assessment');
grid on;

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex06_plane_change_budget.png'), 'Resolution', 200);

%% Local Helper Function
function pts = circular_orbit_eci(r, inc_deg, raan_deg, u_deg)
    r_pf = [r * cosd(u_deg); r * sind(u_deg); zeros(size(u_deg))];
    R3   = [cosd(raan_deg), -sind(raan_deg), 0; sind(raan_deg), cosd(raan_deg), 0; 0, 0, 1];
    R1   = [1, 0, 0; 0, cosd(inc_deg), -sind(inc_deg); 0, sind(inc_deg), cosd(inc_deg)];
    pts  = (R3 * R1) * r_pf;
end