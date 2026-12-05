function dydt = eom_j2(~, y, mu, R_earth, J2)
% EOM_J2 Perturbed equations of motion in ECI including J2 zonal harmonic.
%   y       = [rx; ry; rz; vx; vy; vz] in [km, km/s]
%   mu      = Earth gravitational parameter [km^3/s^2]
%   R_earth = Earth equatorial radius [km]
%   J2      = Second zonal harmonic coefficient [-]

    x = y(1); y_pos = y(2); z = y(3);
    r = sqrt(x^2 + y_pos^2 + z^2);
    u = z / r; % sin(geocentric latitude)

    % Two-body acceleration
    a_2bp = -(mu / r^3) * [x; y_pos; z];

    % J2 perturbation acceleration (a_J2 = grad(U_J2))
    k2   = -(3/2) * J2 * (mu / r^2) * (R_earth / r)^2;
    a_j2 = k2 * [ (1 - 5*u^2) * (x / r);
                  (1 - 5*u^2) * (y_pos / r);
                  (3 - 5*u^2) * (z / r) ];

    dydt = [y(4:6); a_2bp + a_j2];
end