function res = simulate_pn_engagement(N_nav, V_T, V_M, g0, t1, r1, gammaT1, gammaM1, lambda1, xT1, yT1, t_check)
% SIMULATE_PN_ENGAGEMENT Propagates Phase 2 (evasive intercept) under a
% Proportional Navigation gain N_nav until intercept (r <= 1e-3 m).
%   Returns full state histories, checkpoint values at t_check, refined peak
%   load factor via fminbnd, and inertial Cartesian trajectories (x, y).

    x_init = [r1; gammaM1; lambda1; xT1];

    opts_ev = odeset('RelTol', 1e-10, 'AbsTol', 1e-10, ...
                     'MaxStep', 0.02, 'Events', @intercept_event);

    sol = ode45(@(t, x) pn_evasion_ode(t, x, V_T, V_M, N_nav, gammaT1, xT1), ...
                [t1, 40], x_init, opts_ev);

    if isempty(sol.xe)
        error('No intercept achieved within 40 s for N = %.2f.', N_nav);
    end

    tf   = sol.xe(1);
    xf   = sol.ye(:, 1);
    xT_f = xf(4);
    yT_f = yT1 + 0.1 * (xT_f - xT1)^2;

    % Evaluate checkpoint state (e.g., t = 19.5 s)
    if t_check >= t1 && t_check <= tf
        x_chk      = deval(sol, t_check);
        r_chk      = x_chk(1);
        gammaM_chk = x_chk(2);
        lambda_chk = x_chk(3);
        gammaT_chk = gammaT1 - atan(0.2 * (x_chk(4) - xT1));
    else
        r_chk = NaN; gammaM_chk = NaN; lambda_chk = NaN; gammaT_chk = NaN;
    end

    % Dense uniform sampling for smooth plots & load factor profile
    t_grid      = linspace(t1, tf, 2500);
    X_grid      = deval(sol, t_grid);
    r_grid      = X_grid(1, :);
    gammaM_grid = X_grid(2, :);
    lambda_grid = X_grid(3, :);
    xT_grid     = X_grid(4, :);
    gammaT_grid = gammaT1 - atan(0.2 * (xT_grid - xT1));

    n_grid = zeros(size(t_grid));
    for k = 1:numel(t_grid)
        n_grid(k) = pn_load_factor(X_grid(:, k), V_T, V_M, N_nav, g0, gammaT1, xT1);
    end

    % Local peak refinement using bounded minimization (fminbnd)
    [n_peak_coarse, idx_pk] = max(abs(n_grid));
    if idx_pk > 1 && idx_pk < numel(t_grid)
        obj_fn   = @(t) -abs(pn_load_factor(deval(sol, t), V_T, V_M, N_nav, g0, gammaT1, xT1));
        t_nmax   = fminbnd(obj_fn, t_grid(idx_pk - 1), t_grid(idx_pk + 1), optimset('TolX', 1e-12));
        n_signed = pn_load_factor(deval(sol, t_nmax), V_T, V_M, N_nav, g0, gammaT1, xT1);
        n_max    = abs(n_signed);
    else
        t_nmax   = t_grid(idx_pk);
        n_signed = n_grid(idx_pk);
        n_max    = n_peak_coarse;
    end

    % Reconstruct 2D inertial Cartesian trajectories (x, y)
    yT_grid    = yT1 + 0.1 * (xT_grid - xT1).^2;
    alpha_grid = gammaT1 - lambda_grid; % Absolute LOS angle wrt +X axis
    xM_grid    = xT_grid - r_grid .* cos(alpha_grid);
    yM_grid    = yT_grid - r_grid .* sin(alpha_grid);

    % Pack output struct
    res = struct( ...
        'N',          N_nav, ...
        't_check',    t_check, ...
        'r_chk',      r_chk, ...
        'gammaT_chk', gammaT_chk, ...
        'gammaM_chk', gammaM_chk, ...
        'lambda_chk', lambda_chk, ...
        'tf',         tf, ...
        'xT_f',       xT_f, ...
        'yT_f',       yT_f, ...
        'n_max',      n_max, ...
        'n_signed',   n_signed, ...
        't_nmax',     t_nmax, ...
        't',          t_grid, ...
        'r',          r_grid, ...
        'gammaT',     gammaT_grid, ...
        'gammaM',     gammaM_grid, ...
        'lambda',     lambda_grid, ...
        'n',          n_grid, ...
        'xT',         xT_grid, ...
        'yT',         yT_grid, ...
        'xM',         xM_grid, ...
        'yM',         yM_grid);
end

function [value, isterminal, direction] = intercept_event(~, x)
    r_min      = 1e-3; % Stop at 1 mm to avoid 1/r numerical singularity
    value      = x(1) - r_min;
    isterminal = 1;
    direction  = -1;
end