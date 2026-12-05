function dydt = eom_two_body(~, y, mu)
% EOM_TWO_BODY Unperturbed two-body relative equations of motion in ECI.
%   y  = [rx; ry; rz; vx; vy; vz] in [km, km/s]
%   mu = Earth gravitational parameter [km^3/s^2]

    r_vec = y(1:3);
    r     = norm(r_vec);

    a_2bp = -(mu / r^3) * r_vec;
    dydt  = [y(4:6); a_2bp];
end