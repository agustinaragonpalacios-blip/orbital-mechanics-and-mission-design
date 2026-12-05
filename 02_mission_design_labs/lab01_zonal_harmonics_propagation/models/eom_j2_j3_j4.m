function dydt = eom_j2_j3_j4(~, y, mu, R_earth, J2, J3, J4)
% EOM_J2_J3_J4 Perturbed equations of motion in ECI including J2, J3, J4.
%   y       = [rx; ry; rz; vx; vy; vz] in [km, km/s]
%   mu      = Earth gravitational parameter [km^3/s^2]
%   R_earth = Earth equatorial radius [km]
%   J2,J3,J4 = Earth zonal harmonic coefficients [-]

    x = y(1); y_pos = y(2); z = y(3);
    r = sqrt(x^2 + y_pos^2 + z^2);
    u = z / r;
    u2 = u^2; u3 = u^3; u4 = u^4;

    % Two-body acceleration
    a_2bp = -(mu / r^3) * [x; y_pos; z];

    % J2 acceleration
    k2   = -(3/2) * J2 * (mu / r^2) * (R_earth / r)^2;
    a_j2 = k2 * [ (1 - 5*u2) * (x / r);
                  (1 - 5*u2) * (y_pos / r);
                  (3 - 5*u2) * (z / r) ];

    % J3 acceleration
    k3   = (1/2) * J3 * (mu / r^2) * (R_earth / r)^3;
    a_j3 = k3 * [ 5 * (7*u3 - 3*u) * (x / r);
                  5 * (7*u3 - 3*u) * (y_pos / r);
                  3 * (1 - 10*u2 + (35/3)*u4) ];

    % J4 acceleration (fixed missing k4 prefactor in Y-component)
    k4   = (5/8) * J4 * (mu / r^2) * (R_earth / r)^4;
    a_j4 = k4 * [ (3 - 42*u2 + 63*u4) * (x / r);
                  (3 - 42*u2 + 63*u4) * (y_pos / r);
                  (15 - 70*u2 + 63*u4) * u ];

    dydt = [y(4:6); a_2bp + a_j2 + a_j3 + a_j4];
end