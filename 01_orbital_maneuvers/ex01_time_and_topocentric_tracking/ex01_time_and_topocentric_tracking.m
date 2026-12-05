%% =========================================================================
%  EX01: ASTRONOMICAL TIME SYSTEMS & TOPOCENTRIC TRACKING (JWST)
%  =========================================================================
%  Computes Julian Date (JD), Modified Julian Date (MJD), Greenwich and
%  Local Sidereal Time (GST/LST), and transforms James Webb Space Telescope
%  (JWST) state vectors between Geocentric Equatorial (ECI), Heliocentric
%  Ecliptic, and Topocentric Horizon (SEZ -> Azimuth/Elevation) frames.
%  =========================================================================

clear; clc; close all;

%% 1. Epoch & Observer Configuration (UPV, Valencia)
year = 2026; month = 2; day = 9; utc_hour = 13.0; % 2026-Feb-09 13:00:00 UTC

obs_lat_deg = 39.482369;   % Observer geodetic latitude [deg]
obs_lon_deg = -0.343578;   % Observer longitude (East positive) [deg]
obs_alt_km  = 0.015;       % Observer altitude above sea level [km]
R_earth     = 6378.137;    % Earth equatorial radius [km]

%% 2. Julian Date & Local Sidereal Time
JD  = julian_date(year, month, day, utc_hour);
MJD = JD - 2400000.5;
J0  = julian_date(year, month, day, 0.0);

theta_g = greenwich_sidereal_time(J0, utc_hour);
theta_l = mod(theta_g + mod(obs_lon_deg, 360), 360); % Local Sidereal Time [deg]

fprintf('=== TIME SYSTEMS (2026-02-09 13:00 UTC) ===\n');
fprintf('Julian Date (JD):          %.6f\n', JD);
fprintf('Modified Julian Date:      %.6f\n', MJD);
fprintf('Greenwich Sidereal Time:   %.4f deg\n', theta_g);
fprintf('Local Sidereal Time (UPV): %.4f deg\n\n', theta_l);

%% 3. JWST Coordinate Transformations (Horizons Ephemeris at Epoch)
% Geocentric Equatorial (ECI) position of JWST [km]
R_jwst_geq = [-4.979058218744356e5;
               1.266347812849545e6;
               5.557116075813271e5];

% Heliocentric Ecliptic position of Earth [km]
R_earth_hecl = [-1.137621858007084e8;
                 9.404583156388588e7;
                -4.577670381888747e3];

% Obliquity of the ecliptic at J2000 [rad]
epsilon = deg2rad(84381.412 / 3600);
Rx_eq2ecl = [1, 0,             0;
             0, cos(epsilon),  sin(epsilon);
             0, -sin(epsilon), cos(epsilon)];

% Heliocentric Ecliptic position of JWST [km]
R_jwst_hecl = R_earth_hecl + Rx_eq2ecl * R_jwst_geq;

% Topocentric Horizon (SEZ: South-East-Zenith) position of JWST [km]
[R_topo_sez, az_deg, el_deg] = eci_to_topocentric(R_jwst_geq, obs_lat_deg, theta_l, R_earth + obs_alt_km);

fprintf('=== JWST POSITION AT EPOCH ===\n');
fprintf('Geocentric distance:       %.2f km (L2 neighborhood)\n', norm(R_jwst_geq));
fprintf('Heliocentric distance:     %.4f AU\n', norm(R_jwst_hecl) / 149597870.7);
fprintf('Topocentric Azimuth:       %.3f deg\n', az_deg);
fprintf('Topocentric Elevation:     %.3f deg\n', el_deg);
if el_deg < 0
    fprintf('Visibility status:         Below horizon (JWST at L2 is anti-solar; local noon)\n');
else
    fprintf('Visibility status:         Visible above horizon\n');
end

%% 4. 24-Hour Visibility Profile & Skyplot (Fixed ECI Approximation over 1 Day)
hours_vec = linspace(0, 24, 241);
az_vec    = zeros(size(hours_vec));
el_vec    = zeros(size(hours_vec));

for k = 1:numel(hours_vec)
    lst_k = mod(greenwich_sidereal_time(J0, hours_vec(k)) + mod(obs_lon_deg, 360), 360);
    [~, az_vec(k), el_vec(k)] = eci_to_topocentric(R_jwst_geq, obs_lat_deg, lst_k, R_earth + obs_alt_km);
end

fig = figure('Color', 'w', 'Position', [100, 100, 1050, 440]);

% Left subplot: Elevation vs UTC Time
subplot(1, 2, 1);
plot(hours_vec, el_vec, 'b-', 'LineWidth', 1.8); hold on;
yline(0, 'k--', 'Horizon (0°)', 'LineWidth', 1.2, 'LabelHorizontalAlignment', 'left');
plot(utc_hour, el_deg, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('UTC Time [hours]');
ylabel('Elevation [deg]');
title('JWST Elevation from UPV Valencia (2026-02-09)');
xlim([0 24]); grid on;
legend('Elevation profile', 'Horizon', 'Epoch (13:00 UTC)', 'Location', 'south');

% Right subplot: Polar Skyplot (Visible Arc Only)
vis = el_vec >= 0;
pax = polaraxes('Position', [0.57, 0.14, 0.38, 0.74]);
polarplot(pax, deg2rad(az_vec(vis)), 90 - el_vec(vis), 'b.', 'MarkerSize', 8);
pax.ThetaZeroLocation = 'top';
pax.ThetaDir = 'clockwise';
rlim(pax, [0 90]);
rticks(pax, [0 30 60 90]);
rticklabels(pax, {'90° (Zenith)', '60°', '30°', '0° (Horizon)'});
title(pax, 'JWST Visible Sky Track (UPV)');

% Save figure in the same folder as this script
out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex01_jwst_visibility_skyplot.png'), 'Resolution', 200);

%% Local Helper Functions
function JD = julian_date(y, m, d, h)
    % Valid for Gregorian dates between 1901 and 2099 (Curtis Eq. 5.48)
    J0 = 367*y - floor(7*(y + floor((m + 9)/12))/4) + floor(275*m/9) + d + 1721013.5;
    JD = J0 + h/24;
end

function theta_g = greenwich_sidereal_time(J0, utc_hour)
    % Greenwich Sidereal Time [deg] from Julian Date at 0h UTC
    T0 = (J0 - 2451545.0) / 36525.0;
    theta_g0 = mod(100.4606184 + 36000.77004*T0 + 0.000387933*T0^2 - 2.583e-8*T0^3, 360);
    theta_g  = mod(theta_g0 + 360.98564724 * (utc_hour / 24), 360);
end

function [r_sez, az_deg, el_deg] = eci_to_topocentric(r_eci, lat_deg, lst_deg, r_obs)
    % Transforms ECI position vector to Topocentric SEZ, Azimuth, and Elevation
    phi = deg2rad(lat_deg);
    th  = deg2rad(lst_deg);
    Rz  = [ cos(th), sin(th), 0;
           -sin(th), cos(th), 0;
            0,       0,       1];
    Ry  = [ sin(phi), 0, -cos(phi);
            0,        1,  0;
            cos(phi), 0,  sin(phi)];
    r_sez  = Ry * Rz * r_eci - [0; 0; r_obs];
    el_deg = asind(r_sez(3) / norm(r_sez));
    az_deg = mod(atan2d(r_sez(2), -r_sez(1)), 360);
end