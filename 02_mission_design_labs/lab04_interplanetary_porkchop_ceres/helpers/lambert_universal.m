function [v1, v2, converged] = lambert_universal(r1_vec, r2_vec, tof_sec, mu, arc_sign)
% LAMBERT_UNIVERSAL Universal-variable Lambert solver supporting elliptic,
% parabolic, and hyperbolic transfers via safeguarded Newton-Bisection.
%   r1_vec, r2_vec : initial and final position vectors [km]
%   tof_sec        : time of flight [s]
%   mu             : central body gravitational parameter [km^3/s^2]
%   arc_sign       : +1 for Type I (short-way, dTheta < pi)
%                    -1 for Type II (long-way,  dTheta > pi)

    r1_vec = r1_vec(:);
    r2_vec = r2_vec(:);
    v1 = NaN(3, 1);
    v2 = NaN(3, 1);
    converged = false;

    if tof_sec <= 0, return; end

    r1 = norm(r1_vec);
    r2 = norm(r2_vec);
    cos_dth = max(-1.0, min(1.0, dot(r1_vec, r2_vec) / (r1 * r2)));
    A = arc_sign * sqrt(r1 * r2 * (1 + cos_dth));

    % Reject singular 180-degree transfer planes (A -> 0)
    if abs(A) < 1e-6, return; end

    sqrt_mu_tof = sqrt(mu) * tof_sec;

    % Evaluate residual F(z) = sqrt(mu)*t(z) - sqrt(mu)*tof at z = 0 (parabolic)
    [F0, ~, y0] = eval_F_and_dF(0.0, r1, r2, A, sqrt_mu_tof);
    if y0 <= 0, return; end

    if abs(F0) < 1e-9 * sqrt_mu_tof
        z = 0.0;
    else
        % Establish guaranteed monotonic bracket [z_lo, z_hi] with y(z) > 0
        if F0 < 0
            % Elliptic branch: z in (0, 4*pi^2)
            z_lo = 0.0;
            z_hi = 2 * pi^2;
            for iter = 1:40
                [Fh, ~, yh] = eval_F_and_dF(z_hi, r1, r2, A, sqrt_mu_tof);
                if yh > 0 && Fh >= 0, break; end
                z_hi = 0.5 * (z_hi + 4 * pi^2);
            end
        else
            % Hyperbolic branch: z < 0
            z_hi = 0.0;
            if A > 0
                % Analytical lower limit where y(z_min) = 0
                ratio = (r1 + r2) / (A * sqrt(2));
                if ratio <= 1.0, return; end
                z_min = -(2 * acosh(ratio))^2;
                z_lo  = 0.5 * z_min;
                for iter = 1:40
                    [Fl, ~, yl] = eval_F_and_dF(z_lo, r1, r2, A, sqrt_mu_tof);
                    if yl > 0 && Fl <= 0, break; end
                    z_lo = 0.5 * (z_lo + z_min);
                end
            else
                z_lo = -1.0;
                for iter = 1:30
                    [Fl, ~, yl] = eval_F_and_dF(z_lo, r1, r2, A, sqrt_mu_tof);
                    if yl > 0 && Fl <= 0, break; end
                    z_lo = max(z_lo * 2.5, -1e5);
                end
            end
        end

        % Safeguarded Newton-Bisection
        z = 0.5 * (z_lo + z_hi);
        for iter = 1:60
            [Fz, dFz, yz] = eval_F_and_dF(z, r1, r2, A, sqrt_mu_tof);
            if ~(isfinite(Fz) && yz > 0)
                z = 0.5 * (z_lo + z_hi);
                continue;
            end

            if Fz < 0
                z_lo = z;
            else
                z_hi = z;
            end

            if abs(Fz) < 1e-8 * sqrt_mu_tof || abs(z_hi - z_lo) < 1e-11
                converged = true;
                break;
            end

            if isfinite(dFz) && dFz > 0
                z_try = z - Fz / dFz;
            else
                z_try = NaN;
            end

            if z_try > z_lo && z_try < z_hi
                z = z_try;
            else
                z = 0.5 * (z_lo + z_hi);
            end
        end
    end

    [~, ~, y_sol] = eval_F_and_dF(z, r1, r2, A, sqrt_mu_tof);
    if ~(isfinite(y_sol) && y_sol > 0), return; end

    % Lagrange coefficients & terminal velocities
    f_coef = 1 - y_sol / r1;
    g_coef = A * sqrt(y_sol / mu);
    gdot   = 1 - y_sol / r2;

    if abs(g_coef) < 1e-12, return; end

    v1 = (r2_vec - f_coef * r1_vec) / g_coef;
    v2 = (gdot * r2_vec - r1_vec) / g_coef;
    converged = all(isfinite(v1)) && all(isfinite(v2));
end

function [F, dF, y] = eval_F_and_dF(z, r1, r2, A, sqrt_mu_tof)
    [C, S] = stumpff_CS(z);
    y = r1 + r2 + A * (z * S - 1) / sqrt(C);
    if ~(isfinite(y) && y > 0)
        F = NaN; dF = NaN;
        return;
    end

    F = (y / C)^1.5 * S + A * sqrt(y) - sqrt_mu_tof;

    if abs(z) < 1e-6
        dF = (sqrt(2) / 40) * y^1.5 + (A / 8) * (sqrt(y) + A * sqrt(1 / (2 * y)));
    else
        dF = (y / C)^1.5 * ((1 / (2 * z)) * (C - 3 * S / (2 * C)) + 3 * S^2 / (4 * C)) ...
           + (A / 8) * ((3 * S / C) * sqrt(y) + A * sqrt(C / y));
    end
end

function [C, S] = stumpff_CS(z)
    if z > 1e-6
        sz = sqrt(z);
        C  = (1 - cos(sz)) / z;
        S  = (sz - sin(sz)) / (sz^3);
    elseif z < -1e-6
        sz = sqrt(-z);
        C  = (cosh(sz) - 1) / (-z);
        S  = (sinh(sz) - sz) / (sz^3);
    else
        C  = 1/2 - z/24 + z^2/720;
        S  = 1/6 - z/120 + z^2/5040;
    end
end