%% =========================================================================
%  EX11: PURE PURSUIT GUIDANCE LAW & LATERAL LOAD FACTOR ANALYSIS
%  =========================================================================
%  Simulates a 2D Pure Pursuit intercept against a constant-velocity target
%  using MATLAB's adaptive RK45 solver (ode45) with terminal intercept event
%  detection. Evaluates time of flight, intermediate engagement state, and
%  peak normal load factor n_max = (V_M * V_T * |sin(phi)|) / (r * g).
%  =========================================================================

clear; clc; close all;

%% 1. Engagement Parameters
V_T = 300;      % Target constant horizontal speed [m/s]
V_M = 515;      % Pursuer constant speed [m/s] (ratio V_M/V_T = 1.72 < 2 -> finite n_max)
xT0 = 4200;     % Target initial X position [m]
yT0 = 3200;     % Target initial Y position [m]
xM0 = 0;        % Pursuer initial X position [m]
yM0 = 0;        % Pursuer initial Y position [m]
g0  = 9.81;     % Standard gravity [m/s^2]

%% 2. Numerical Integration (ode45 with Terminal Impact Event)
opts = odeset('Events', @(t, Y) intercept_event(t, Y, V_T, xT0, yT0), ...
              'RelTol', 1e-9, 'AbsTol', 1e-9);

sol = ode45(@(t, Y) pure_pursuit_ode(t, Y, V_T, V_M, xT0, yT0), [0 100], [xM0; yM0], opts);

t_f   = sol.x(end);
xT_tf = xT0 + V_T * t_f;
yT_tf = yT0;

%% 3. Evaluation at Checkpoint t_w = 21.4 s
t_w   = 21.4;
Y_tw  = deval(sol, t_w);
xM_tw = Y_tw(1); yM_tw = Y_tw(2);
xT_tw = xT0 + V_T * t_w; yT_tw = yT0;
r_tw  = hypot(xT_tw - xM_tw, yT_tw - yM_tw);

%% 4. High-Resolution Trajectory & Normal Load Factor Profile
t_grid  = linspace(0, t_f, 10000);
Y_grid  = deval(sol, t_grid);
xM_grid = Y_grid(1, :);
yM_grid = Y_grid(2, :);
xT_grid = xT0 + V_T * t_grid;
yT_grid = yT0 * ones(size(t_grid));

r_grid       = hypot(xT_grid - xM_grid, yT_grid - yM_grid);
sin_phi_grid = (yT_grid - yM_grid) ./ r_grid;
n_load_grid  = (V_M * V_T .* abs(sin_phi_grid)) ./ (r_grid * g0);

[n_max, idx_max] = max(n_load_grid);
t_nmax           = t_grid(idx_max);
phi_nmax_deg     = atan2d(yT_grid(idx_max) - yM_grid(idx_max), ...
                          xT_grid(idx_max) - xM_grid(idx_max));

%% 5. Console Report
fprintf('=== PURE PURSUIT GUIDANCE SUMMARY (V_M/V_T = %.2f) ===\n', V_M / V_T);
fprintf('Time of Flight (t_f):      %.4f s\n', t_f);
fprintf('Intercept Point:           (%.2f, %.2f) m\n\n', xT_tf, yT_tf);

fprintf('--- State at Checkpoint t_w = %.1f s ---\n', t_w);
fprintf('Relative Range r(t_w):     %.2f m\n', r_tw);
fprintf('Target Position:           (%.2f, %.2f) m\n', xT_tw, yT_tw);
fprintf('Pursuer Position:          (%.2f, %.2f) m\n\n', xM_tw, yM_tw);

fprintf('--- Peak Lateral Load Factor ---\n');
fprintf('Time of Peak Load (t_max): %.4f s\n', t_nmax);
fprintf('Max Load Factor (n_max):   %.4f g\n', n_max);
fprintf('LOS Angle phi(t_max):      %.4f deg\n', phi_nmax_deg);

%% 6. Visualization: Intercept Geometry & Load Factor Profile
fig = figure('Color', 'w', 'Position', [80, 100, 1160, 480]);

% Left panel: 2D Engagement Trajectory
subplot(1, 2, 1); hold on;
plot(xT_grid/1000, yT_grid/1000, 'r--', 'LineWidth', 1.8);
plot(xM_grid/1000, yM_grid/1000, 'b-',  'LineWidth', 2.0);
plot(xT0/1000, yT0/1000, 'ro', 'MarkerSize', 7, 'MarkerFaceColor', 'r');
plot(xM0/1000, yM0/1000, 'bo', 'MarkerSize', 7, 'MarkerFaceColor', 'b');
plot(xM_tw/1000, yM_tw/1000, 'gs', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
plot(xT_tf/1000, yT_tf/1000, 'k*', 'MarkerSize', 11, 'LineWidth', 1.6);

% Line-of-sight vector at peak load factor
plot([xM_grid(idx_max), xT_grid(idx_max)]/1000, ...
     [yM_grid(idx_max), yT_grid(idx_max)]/1000, 'm:', 'LineWidth', 1.5);

axis equal; grid on;
xlabel('Downrange X [km]'); ylabel('Crossrange / Altitude Y [km]');
title('2D Pure Pursuit Intercept Trajectory');
legend('Target Path', 'Pursuer Path', 'Target Start', 'Pursuer Start', ...
       sprintf('Checkpoint (t=%.1f s)', t_w), 'Intercept Point', 'LOS at n_{max}', ...
       'Location', 'southeast');

% Right panel: Normal Load Factor vs. Time
subplot(1, 2, 2); hold on;
plot(t_grid, n_load_grid, 'k-', 'LineWidth', 1.9);
plot(t_nmax, n_max, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xline(t_w, 'g--', sprintf('t_w = %.1f s', t_w), 'LineWidth', 1.2);

grid on;
xlabel('Flight Time [s]');
ylabel('Lateral Load Factor, n [g]');
title('Pursuer Normal Load Factor Evolution');
legend('n(t)', sprintf('Peak n_{max} = %.2f g at t = %.2f s', n_max, t_nmax), ...
       'Checkpoint t_w', 'Location', 'northwest');

out_dir = fileparts(mfilename('fullpath'));
if isempty(out_dir), out_dir = pwd; end
exportgraphics(fig, fullfile(out_dir, 'ex11_pure_pursuit_guidance.png'), 'Resolution', 200);

%% Local Helper Functions
function dYdt = pure_pursuit_ode(t, Y, V_T, V_M, xT0, yT0)
    xT = xT0 + V_T * t;
    yT = yT0;
    dx = xT - Y(1);
    dy = yT - Y(2);
    r  = hypot(dx, dy);

    dYdt = [V_M * dx / r;
            V_M * dy / r];
end

function [value, isterminal, direction] = intercept_event(t, Y, V_T, xT0, yT0)
    xT = xT0 + V_T * t;
    yT = yT0;
    r  = hypot(xT - Y(1), yT - Y(2));

    value      = r - 0.5; % Stop at 0.5 m intercept radius to avoid r -> 0 singularity
    isterminal = 1;
    direction  = -1;
end