function [r_vec, v_vec, nu_rad] = coe_to_rv_at_day(body, day, mu)
% COE_TO_RV_AT_DAY Computes heliocentric ecliptic state vector (r, v) [km, km/s]
% and true anomaly [rad] of a celestial body at elapsed days since epoch.
%   body : struct with fields a [km], e [-], i [rad], Omega [rad],
%          omega [rad], n [rad/s], M0 [rad]

    sec_day = 86400.0;
    M = mod(body.M0 + body.n * sec_day * day, 2*pi);

    % Solve Kepler's equation (E - e*sin(E) = M) via Newton-Raphson
    E = M;
    for k = 1:12
        dE = (E - body.e * sin(E) - M) / (1 - body.e * cos(E));
        E  = E - dE;
        if abs(dE) < 1e-13, break; end
    end

    nu_rad = mod(2 * atan2(sqrt(1 + body.e) * sin(E / 2), ...
                           sqrt(1 - body.e) * cos(E / 2)), 2*pi);

    p     = body.a * (1 - body.e^2);
    r_mag = p / (1 + body.e * cos(nu_rad));
    r_pf  = [r_mag * cos(nu_rad); r_mag * sin(nu_rad); 0];
    v_pf  = sqrt(mu / p) * [-sin(nu_rad); body.e + cos(nu_rad); 0];

    % Perifocal-to-Heliocentric Ecliptic rotation matrix: Rz(Omega)*Rx(i)*Rz(omega)
    cO = cos(body.Omega); sO = sin(body.Omega);
    ci = cos(body.i);     si = sin(body.i);
    co = cos(body.omega); so = sin(body.omega);

    Rz_O = [cO, -sO, 0; sO, cO, 0; 0, 0, 1];
    Rx_i = [1, 0, 0; 0, ci, -si; 0, si, ci];
    Rz_o = [co, -so, 0; so, co, 0; 0, 0, 1];
    Q    = Rz_O * Rx_i * Rz_o;

    r_vec = Q * r_pf;
    v_vec = Q * v_pf;
end